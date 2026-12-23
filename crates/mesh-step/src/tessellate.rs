//! A watertight tessellation of the faces of a STEP B-rep (STP-05): the
//! start mesh a remesher projects onto the exact faces, and the picture a
//! viewer draws.
//!
//! Method, edges first (as in every B-rep mesher since the 1990s; see
//! Borouchaki et al. 1997 and the Gmsh papers for the parameter-plane
//! form): every CAD edge is cut once, adaptively to a chord tolerance, a
//! largest turn and a longest piece, and the faces that share it all use
//! those points, so the triangles meet edge to edge along every CAD edge.
//! Then each face is triangulated in its parameter plane by a constrained
//! Delaunay triangulation of its boundary points, the parameters scaled by
//! the surface's mean stretch so the triangles are not needlessly thin, and
//! refined by inserting points until every triangle lies within the chord
//! tolerance of the surface. Every triangle carries its CAD face number and
//! every corner its (u, v) on that face.
//!
//! A face whose loops wrap around a periodic direction (a cylinder band
//! between two full circles) is cut along a line of constant parameter
//! through one of its boundary points. A face that cannot be triangulated
//! in its parameter plane (loops that wrap both ways, a parametrisation
//! that folds) is not triangulated and is listed by number with the reason:
//! it is left for the topology-first method of Zhou et al. (2026), which
//! the maintainer chose for such faces.

use std::hash::{BuildHasherDefault, DefaultHasher};

/// A fixed hasher: the start mesh, and so the facet numbers patch maps
/// refer to, is the same in every run.
type HashMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<DefaultHasher>>;

use crate::Vec3;
use crate::cad::CadSurface;
use crate::planar::{CORNERS, Cdt, P2, Refused, distance};
use crate::step::StepBrep;
use crate::trimmed::TrimmedFace;

/// How fine a tessellation is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TessOptions {
    /// The largest distance of a triangle or an edge piece from the exact
    /// surface or curve (metres).
    pub chord: f64,
    /// The largest turn of the tangent along an edge piece and of the
    /// normal over a triangle (degrees).
    pub angle_deg: f64,
    /// The longest triangle edge (metres); `None`: no limit.
    pub max_edge: Option<f64>,
}

impl TessOptions {
    /// A coarse start mesh for a model whose box has the diagonal
    /// `diagonal`: chord 1/500 of it, 30°, edges up to 1/10 of it.
    pub fn coarse(diagonal: f64) -> Self {
        Self {
            chord: 2e-3 * diagonal,
            angle_deg: 30.0,
            max_edge: Some(0.1 * diagonal),
        }
    }
}

/// The triangles of the faces of a B-rep, closed along the CAD edges.
#[derive(Clone, Debug, Default)]
pub struct Tessellation {
    pub points: Vec<Vec3>,
    /// Triangles, counter-clockwise seen from the face's outward side.
    pub triangles: Vec<[usize; 3]>,
    /// The CAD face number (the file's reading order) of every triangle.
    pub face_of: Vec<usize>,
    /// The (u, v) of every triangle corner on its face's surface.
    pub uv: Vec<[[f64; 2]; 3]>,
    /// For every CAD edge, the points it was cut at, in the curve's
    /// direction (empty for an edge no chosen face uses).
    pub edge_points: Vec<Vec<usize>>,
    /// The CAD vertex a point is, if it is one (`None` for points inside
    /// edges and faces).
    pub vertex_of: Vec<Option<usize>>,
    /// The faces not triangulated, by number, and why.
    pub refused: Vec<(usize, String)>,
    /// The largest distance of a triangle centre from its face that was
    /// left (metres), per face (0 for refused faces).
    pub deviation: Vec<f64>,
}

impl Tessellation {
    /// The edges of the triangles used by other than two triangles, as
    /// point pairs: empty when the tessellation is closed.
    pub fn open_edges(&self) -> Vec<[usize; 2]> {
        let mut count: HashMap<(usize, usize), i32> = HashMap::default();
        for t in &self.triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                *count.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        let mut out: Vec<[usize; 2]> = count
            .into_iter()
            .filter(|&(_, c)| c != 2)
            .map(|((a, b), _)| [a, b])
            .collect();
        out.sort_unstable();
        out
    }
}

/// Welds points closer than a tolerance, by a grid of cells of that size.
struct Welder {
    tol: f64,
    cells: HashMap<[i64; 3], Vec<usize>>,
}

impl Welder {
    fn key(&self, p: Vec3) -> [i64; 3] {
        [p.x, p.y, p.z].map(|c| (c / self.tol).floor() as i64)
    }

    fn find(&self, points: &[Vec3], p: Vec3) -> Option<usize> {
        let k = self.key(p);
        let mut best: Option<(f64, usize)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(list) = self.cells.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) else {
                        continue;
                    };
                    for &i in list {
                        let d = (points[i] - p).length();
                        if d <= self.tol && best.is_none_or(|b| d < b.0) {
                            best = Some((d, i));
                        }
                    }
                }
            }
        }
        best.map(|b| b.1)
    }

    fn add(&mut self, i: usize, p: Vec3) {
        let k = self.key(p);
        self.cells.entry(k).or_default().push(i);
    }
}

fn angle_between(a: Vec3, b: Vec3) -> f64 {
    let (la, lb) = (a.length(), b.length());
    if la <= 0.0 || lb <= 0.0 {
        return 0.0;
    }
    (a.dot(b) / (la * lb)).clamp(-1.0, 1.0).acos().to_degrees()
}

/// The parameters an edge curve is cut at between `t0` and `t1`: the
/// interval is halved until each piece lies within the tolerances.
fn cut_curve(
    curve: &crate::cad::NurbsCurve,
    t0: f64,
    t1: f64,
    pieces: usize,
    o: &TessOptions,
) -> Vec<f64> {
    let mut out = vec![t0];
    let mut stack: Vec<(f64, f64, usize)> = Vec::new();
    for k in (0..pieces).rev() {
        let a = t0 + (t1 - t0) * k as f64 / pieces as f64;
        let b = t0 + (t1 - t0) * (k + 1) as f64 / pieces as f64;
        stack.push((a, b, 0));
    }
    while let Some((a, b, depth)) = stack.pop() {
        let m = 0.5 * (a + b);
        let (pa, da, _) = curve.eval(a);
        let (pb, db, _) = curve.eval(b);
        let pm = curve.point(m);
        // the chord's distance from the curve, at its middle and quarters
        let q1 = curve.point(0.5 * (a + m));
        let q3 = curve.point(0.5 * (m + b));
        let chord = (pm - (pa + pb) * 0.5)
            .length()
            .max((q1 - (pa * 0.75 + pb * 0.25)).length())
            .max((q3 - (pa * 0.25 + pb * 0.75)).length());
        let long = o.max_edge.is_some_and(|l| (pb - pa).length() > l);
        let split = depth < 24 && (chord > o.chord || angle_between(da, db) > o.angle_deg || long);
        if split {
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        } else {
            out.push(b);
        }
    }
    out
}

/// The point and normal of `s` at (u, v), a periodic parameter of a
/// B-spline surface wrapped into its domain first (its evaluation clamps).
fn surface_at(s: &CadSurface, periods: [Option<f64>; 2], u: f64, v: f64) -> Option<(Vec3, Vec3)> {
    if let CadSurface::Nurbs(n) = s {
        let ((u0, _), (v0, _)) = n.domain();
        let w = |x: f64, x0: f64, p: Option<f64>| match p {
            Some(p) if p > 0.0 => x0 + (x - x0).rem_euclid(p),
            _ => x,
        };
        return s.at(w(u, u0, periods[0]), w(v, v0, periods[1]));
    }
    s.at(u, v)
}

/// The surface's stretch along u and v near parameters `uv`: the lengths
/// of its parameter derivatives, by central differences.
fn stretch(
    s: &CadSurface,
    periods: [Option<f64>; 2],
    uv: [f64; 2],
    h: [f64; 2],
) -> Option<[f64; 2]> {
    let p = |u: f64, v: f64| surface_at(s, periods, u, v).map(|x| x.0);
    let du = (p(uv[0] + h[0], uv[1])? - p(uv[0] - h[0], uv[1])?).length() / (2.0 * h[0]);
    let dv = (p(uv[0], uv[1] + h[1])? - p(uv[0], uv[1] - h[1])?).length() / (2.0 * h[1]);
    Some([du, dv])
}

/// Even–odd: whether `p` lies inside the closed polygons `loops`.
fn inside(loops: &[Vec<P2>], p: P2) -> bool {
    let mut odd = false;
    for l in loops {
        let n = l.len();
        for i in 0..n {
            let (a, b) = (l[i], l[(i + 1) % n]);
            if (a[1] > p[1]) != (b[1] > p[1]) {
                let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
                if x > p[0] {
                    odd = !odd;
                }
            }
        }
    }
    odd
}

/// A boundary point of a face: its point number and its (u, v).
type LoopPoint = (usize, [f64; 2]);

/// Tessellate the faces numbered `faces` of `brep` (all when empty).
pub fn tessellate(brep: &StepBrep, faces: &[usize], o: &TessOptions) -> Tessellation {
    let chosen: Vec<usize> = if faces.is_empty() {
        (0..brep.faces.len()).collect()
    } else {
        faces.to_vec()
    };
    let mut out = Tessellation {
        edge_points: vec![Vec::new(); brep.edges.len()],
        deviation: vec![0.0; brep.faces.len()],
        ..Default::default()
    };
    // the model's size, for the weld tolerance
    let (mut lo, mut hi) = (
        Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for e in &brep.edges {
        for p in e.ends {
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
    }
    let diagonal = (hi - lo).length();
    let diagonal = if diagonal.is_finite() && diagonal > 0.0 {
        diagonal
    } else {
        1.0
    };
    let tol = brep
        .precision
        .unwrap_or(0.0)
        .max(1e-9 * diagonal)
        .min(1e-3 * diagonal);
    let mut welder = Welder {
        tol,
        cells: HashMap::default(),
    };
    // 1. the vertices: the ends of the open edges, welded
    let used: Vec<bool> = {
        let mut u = vec![false; brep.edges.len()];
        for &f in &chosen {
            for &e in &brep.faces[f].edges {
                u[e] = true;
            }
        }
        u
    };
    let closed_edge = |e: usize| {
        let [p, q] = brep.edges[e].ends;
        (p - q).length() <= tol
    };
    let mut vertices = 0usize;
    let mut vertex_point = |out: &mut Tessellation, welder: &mut Welder, p: Vec3| {
        if let Some(i) = welder.find(&out.points, p) {
            return i;
        }
        out.points.push(p);
        out.vertex_of.push(Some(vertices));
        vertices += 1;
        let i = out.points.len() - 1;
        welder.add(i, p);
        i
    };
    let mut ends: Vec<[usize; 2]> = vec![[usize::MAX; 2]; brep.edges.len()];
    for e in 0..brep.edges.len() {
        if used[e] && !closed_edge(e) {
            ends[e] = brep.edges[e]
                .ends
                .map(|p| vertex_point(&mut out, &mut welder, p));
        }
    }
    // 2. every edge cut once
    for e in 0..brep.edges.len() {
        if !used[e] {
            continue;
        }
        let c = &brep.edges[e].curve;
        let (a, b) = c.domain();
        let spans = c.knots.windows(2).filter(|w| w[1] > w[0]).count().max(1);
        if closed_edge(e) {
            // a full circle starts at its curve's origin, not at a vertex;
            // it is cut at every vertex on it, and a loop that runs it
            // starts where it enters (see `face`)
            let mut on: Vec<(f64, usize)> = (0..out.points.len())
                .filter(|&i| out.vertex_of[i].is_some())
                .map(|i| (i, c.closest(out.points[i])))
                .filter(|(i, cp)| (cp.point - out.points[*i]).length() <= tol)
                .map(|(i, cp)| (cp.parameter, i))
                .collect();
            if on.is_empty() {
                on.push((a, vertex_point(&mut out, &mut welder, c.point(a))));
            }
            on.sort_by(|x, y| x.0.total_cmp(&y.0));
            on.dedup_by(|x, y| x.1 == y.1);
            let share = |x: f64| ((x / (b - a)) * spans.max(4) as f64).ceil().max(1.0) as usize;
            let mut ids = vec![on[0].1];
            for k in 0..on.len() {
                let (t0, _) = on[k];
                let (t1, v1) = if k + 1 < on.len() {
                    on[k + 1]
                } else {
                    (on[0].0 + (b - a), on[0].1)
                };
                // a piece that runs over the end of the domain: two parts
                let mut ts = Vec::new();
                if t1 <= b + 1e-12 * (b - a) {
                    ts.extend(cut_curve(c, t0, t1.min(b), share(t1 - t0), o));
                } else {
                    if b - t0 > 1e-12 * (b - a) {
                        ts.extend(cut_curve(c, t0, b, share(b - t0), o));
                    }
                    let rest = t1 - (b - a);
                    if rest - a > 1e-12 * (b - a) {
                        let second = cut_curve(c, a, rest, share(rest - a), o);
                        ts.extend(second.into_iter().skip(usize::from(!ts.is_empty())));
                    }
                }
                for &t in ts.iter().take(ts.len().saturating_sub(1)).skip(1) {
                    out.points.push(c.point(t));
                    out.vertex_of.push(None);
                    ids.push(out.points.len() - 1);
                }
                ids.push(v1);
            }
            out.edge_points[e] = ids;
        } else {
            let ts = cut_curve(c, a, b, spans, o);
            let mut ids = vec![ends[e][0]];
            for &t in &ts[1..ts.len() - 1] {
                out.points.push(c.point(t));
                out.vertex_of.push(None);
                ids.push(out.points.len() - 1);
            }
            ids.push(ends[e][1]);
            out.edge_points[e] = ids;
        }
    }
    // 3. every face in its parameter plane
    for &f in &chosen {
        if let Err(why) = face(brep, f, o, &mut out) {
            out.refused.push((f, why));
        }
    }
    out
}

/// Triangulate face `f` into `out`, or say why it cannot be.
fn face(brep: &StepBrep, f: usize, o: &TessOptions, out: &mut Tessellation) -> Result<(), String> {
    let face = &brep.faces[f];
    let s = &face.surface;
    let periods = TrimmedFace::periods_of(s);
    // the loops as point numbers, each closed (last = first)
    let mut loops: Vec<Vec<LoopPoint>> = Vec::new();
    let mut wraps: Vec<[i64; 2]> = Vec::new();
    for lp in &face.loops {
        let mut ids: Vec<usize> = Vec::new();
        for (k, &(e, forward)) in lp.iter().enumerate() {
            let pts = &out.edge_points[e];
            let mut run: Vec<usize> = if forward {
                pts.clone()
            } else {
                pts.iter().rev().copied().collect()
            };
            if run.len() > 2 && run.first() == run.last() {
                // a closed edge: start where the loop enters it, the end of
                // the edge before (cyclically)
                let (pe, pf) = lp[(k + lp.len() - 1) % lp.len()];
                let prev = &out.edge_points[pe];
                let entry = ids
                    .last()
                    .copied()
                    .or(if pf { prev.last() } else { prev.first() }.copied());
                run.pop();
                if let Some(at) = entry.and_then(|v| run.iter().position(|&x| x == v)) {
                    run.rotate_left(at);
                }
                run.push(run[0]);
            }
            for (k, id) in run.into_iter().enumerate() {
                if k == 0 && ids.last() == Some(&id) {
                    continue;
                }
                ids.push(id);
            }
        }
        if ids.len() < 3 {
            continue;
        }
        if ids.first() != ids.last() {
            ids.push(ids[0]);
        }
        let pts: Vec<Vec3> = ids.iter().map(|&i| out.points[i]).collect();
        let (uv, _) = TrimmedFace::unwrap(s, &pts, periods);
        if uv.len() != pts.len() {
            return Err("a boundary point has no parameters on the surface".into());
        }
        let d = [
            uv[uv.len() - 1][0] - uv[0][0],
            uv[uv.len() - 1][1] - uv[0][1],
        ];
        wraps.push(std::array::from_fn(|i| match periods[i] {
            Some(p) => (d[i] / p).round() as i64,
            None => 0,
        }));
        loops.push(ids.into_iter().zip(uv).collect());
    }
    if loops.is_empty() {
        return Err("it has no boundary loop".into());
    }
    let wrap_u = wraps.iter().any(|w| w[0] != 0);
    let wrap_v = wraps.iter().any(|w| w[1] != 0);
    if wrap_u && wrap_v {
        return Err("its loops wrap around both directions of its surface".into());
    }
    // the parameter scale: the mean stretch over the boundary points
    let all: Vec<[f64; 2]> = loops.iter().flatten().map(|p| p.1).collect();
    let (mut ulo, mut uhi, mut vlo, mut vhi) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in &all {
        ulo = ulo.min(p[0]);
        uhi = uhi.max(p[0]);
        vlo = vlo.min(p[1]);
        vhi = vhi.max(p[1]);
    }
    let h = [
        1e-4 * (uhi - ulo).max(periods[0].unwrap_or(0.0)).max(1e-12),
        1e-4 * (vhi - vlo).max(periods[1].unwrap_or(0.0)).max(1e-12),
    ];
    let mut scale = [0.0, 0.0];
    let mut n = 0.0;
    for p in &all {
        if let Some([a, b]) = stretch(s, periods, *p, h)
            && a.is_finite()
            && b.is_finite()
        {
            scale[0] += a;
            scale[1] += b;
            n += 1.0;
        }
    }
    if n == 0.0 {
        return Err("its surface cannot be evaluated at its boundary".into());
    }
    let mut scale = scale.map(|x| x / n);
    // whether the surface's normal is S_u × S_v (+1) or its opposite: the
    // side a counter-clockwise triangle of the parameter plane faces
    let mut nsign = 0.0;
    let mut best = 0.0;
    for p in &all {
        let at = |u: f64, v: f64| surface_at(s, periods, u, v).map(|x| x.0);
        let (Some(a), Some(b), Some(c), Some(d), Some((_, nrm))) = (
            at(p[0] + h[0], p[1]),
            at(p[0] - h[0], p[1]),
            at(p[0], p[1] + h[1]),
            at(p[0], p[1] - h[1]),
            surface_at(s, periods, p[0], p[1]),
        ) else {
            continue;
        };
        let cross = (a - b).cross(c - d);
        let size = cross.length();
        if size > best {
            best = size;
            nsign = if cross.dot(nrm) >= 0.0 { 1.0 } else { -1.0 };
        }
    }
    if nsign == 0.0 {
        return Err("its surface has no normal at its boundary".into());
    }
    // a pole (a cone's apex) gives one stretch 0 on part of the loop only;
    // a stretch of 0 everywhere would collapse the plane
    let floor = 1e-9 * scale[0].max(scale[1]).max(f64::MIN_POSITIVE);
    scale = scale.map(|x| x.max(floor));
    // 4. a face whose loops wrap is cut along a line of constant parameter
    let wrap_dir = if wrap_u {
        Some(0)
    } else if wrap_v {
        Some(1)
    } else {
        None
    };
    let mut interior: Vec<(Vec3, [f64; 2])> = Vec::new();
    if let Some(i) = wrap_dir {
        let period = periods[i].unwrap_or(0.0);
        let wrapping: Vec<usize> = (0..loops.len()).filter(|&k| wraps[k][i] != 0).collect();
        if wrapping.len() != 2 {
            return Err(format!(
                "{} of its loops wrap around its surface (2 are handled)",
                wrapping.len()
            ));
        }
        let (ka, kb) = (wrapping[0], wrapping[1]);
        // A from its first point around; B from its point nearest A's start
        // along the wrapped parameter
        let a = loops[ka].clone();
        let c = a[0].1[i];
        let mut b = loops[kb].clone();
        b.pop();
        let near = (0..b.len())
            .min_by(|&x, &y| {
                let dx = (b[x].1[i] - c - period * ((b[x].1[i] - c) / period).round()).abs();
                let dy = (b[y].1[i] - c - period * ((b[y].1[i] - c) / period).round()).abs();
                dx.total_cmp(&dy)
            })
            .unwrap_or(0);
        b.rotate_left(near);
        // re-unwrap B from its new start, then place it next to A's end
        let first = b[0];
        b.push(first);
        for k in 1..b.len() {
            let prev = b[k - 1].1[i];
            let d = b[k].1[i] - prev;
            b[k].1[i] = prev + d - period * (d / period).round();
        }
        let a_end = a[a.len() - 1].1;
        let shift = a_end[i] - b[0].1[i];
        let shift = period * (shift / period).round();
        for p in b.iter_mut() {
            p.1[i] += shift;
        }
        let b_end = b[b.len() - 1].1;
        // the cut lines, sampled at the boundary spacing
        let seam = |from: [f64; 2], to: [f64; 2], interior: &mut Vec<(Vec3, [f64; 2])>| {
            // cut like an edge curve: halved until each piece lies within
            // the chord, the turn and the longest piece
            let lerp = |f: f64| {
                [
                    from[0] + (to[0] - from[0]) * f,
                    from[1] + (to[1] - from[1]) * f,
                ]
            };
            let at = |f: f64| {
                let q = lerp(f);
                surface_at(s, periods, q[0], q[1]).map(|x| x.0)
            };
            let mut fs = vec![0.0];
            let mut stack = vec![(0.0f64, 1.0f64, 0usize)];
            while let Some((x, y, depth)) = stack.pop() {
                let m = 0.5 * (x + y);
                let split = match (at(x), at(m), at(y), at(0.5 * (x + m)), at(0.5 * (m + y))) {
                    (Some(px), Some(pm), Some(py), Some(q1), Some(q3)) => {
                        let chord = (pm - (px + py) * 0.5)
                            .length()
                            .max((q1 - (px * 0.75 + py * 0.25)).length())
                            .max((q3 - (px * 0.25 + py * 0.75)).length());
                        let turn = angle_between(q1 - px, py - q3);
                        let long = o.max_edge.is_some_and(|l| (py - px).length() > l);
                        chord > o.chord || turn > o.angle_deg || long || depth < 1
                    }
                    _ => false,
                };
                if split && depth < 16 {
                    stack.push((m, y, depth + 1));
                    stack.push((x, m, depth + 1));
                } else {
                    fs.push(y);
                }
            }
            let k = fs.len() - 1;
            let mut pts = Vec::new();
            for &f in &fs[1..k] {
                let uv = lerp(f);
                if let Some((p, _)) = surface_at(s, periods, uv[0], uv[1]) {
                    interior.push((p, uv));
                    pts.push((usize::MAX - interior.len(), uv));
                }
            }
            pts
        };
        let mut merged: Vec<LoopPoint> = a.clone();
        // the cut back is the same line one period over: the same points
        let back: Vec<LoopPoint> = seam(a_end, b[0].1, &mut interior);
        let offset = a[0].1[i] - a_end[i];
        merged.extend(back.iter().copied());
        merged.extend(b.iter().copied());
        merged.extend(back.iter().rev().map(|&(id, mut uv)| {
            uv[i] += offset;
            (id, uv)
        }));
        merged.push(a[0]);
        if (b_end[i] - a[0].1[i]).abs() > 1e-6 * period {
            return Err("its wrapping loops do not run in opposite directions".into());
        }
        let mut k = 0;
        loops.retain(|_| {
            k += 1;
            k - 1 != ka && k - 1 != kb
        });
        loops.insert(0, merged);
    }
    // each loop was unwrapped on its own: bring the holes into the turn of
    // the outer loop, the one that spans the most
    for (i, period) in periods.iter().enumerate() {
        let Some(period) = *period else { continue };
        let range = |l: &[LoopPoint]| {
            l.iter()
                .map(|p| p.1[i])
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                })
        };
        let (start, _) = loops
            .iter()
            .map(|l| range(l))
            .max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0)))
            .unwrap_or_default();
        for l in &mut loops {
            let turns = ((range(l).0 - start) / period + 1e-9).floor();
            for p in l.iter_mut() {
                p.1[i] -= turns * period;
            }
        }
    }
    // 5. constrained Delaunay in the scaled plane
    let sc = |uv: [f64; 2]| [uv[0] * scale[0], uv[1] * scale[1]];
    let (mut min, mut max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in loops.iter().flatten() {
        let q = sc(p.1);
        for k in 0..2 {
            min[k] = min[k].min(q[k]);
            max[k] = max[k].max(q[k]);
        }
    }
    let mut cdt = Cdt::new(min, max);
    // what each triangulation vertex is: a point number (or usize::MAX -
    // j for the j-th cut-line point) and its (u, v)
    let mut what: Vec<(usize, [f64; 2])> = vec![(usize::MAX, [0.0; 2]); CORNERS];
    let mut scaled_loops: Vec<Vec<P2>> = Vec::new();
    for l in &loops {
        let mut verts = Vec::with_capacity(l.len());
        for &(id, uv) in &l[..l.len() - 1] {
            let v = match cdt.insert(sc(uv)) {
                Ok(v) => {
                    if what.len() <= v {
                        what.resize(v + 1, (usize::MAX, [0.0; 2]));
                    }
                    what[v] = (id, uv);
                    v
                }
                Err(Refused::Duplicate(v)) => {
                    if what[v].0 != id {
                        return Err("two boundary points meet in its parameter plane".into());
                    }
                    v
                }
                Err(_) => return Err("a boundary point could not be placed".into()),
            };
            verts.push(v);
        }
        for k in 0..verts.len() {
            let (a, b) = (verts[k], verts[(k + 1) % verts.len()]);
            if a != b {
                cdt.constrain(a, b).map_err(|e| {
                    format!("its boundary crosses itself in its parameter plane ({e})")
                })?;
            }
        }
        scaled_loops.push(l.iter().map(|p| sc(p.1)).collect());
    }
    cdt.label_regions();
    let centroid = |cdt: &Cdt, t: usize| {
        let [a, b, c] = cdt.tris[t].map(|v| cdt.points[v]);
        [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0]
    };
    let mut region_in: HashMap<usize, bool> = HashMap::default();
    for t in 0..cdt.tris.len() {
        if cdt.alive[t] && !region_in.contains_key(&cdt.region[t]) {
            let corner = cdt.tris[t].iter().any(|&v| v < CORNERS);
            let r = !corner && inside(&scaled_loops, centroid(&cdt, t));
            region_in.insert(cdt.region[t], r);
        }
    }
    let unscale = |q: P2| [q[0] / scale[0], q[1] / scale[1]];
    let point_of = |what: &[(usize, [f64; 2])],
                    interior: &[(Vec3, [f64; 2])],
                    out: &Tessellation,
                    v: usize| {
        let (id, uv) = what[v];
        if id < out.points.len() {
            out.points[id]
        } else if id != usize::MAX && id >= usize::MAX - interior.len() {
            interior[usize::MAX - id - 1].0
        } else {
            surface_at(s, periods, uv[0], uv[1])
                .map_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN), |x| x.0)
        }
    };
    // 6. refine: a point at the centre of every triangle too far from the
    // surface, too long or turning too much
    // Boundary points on a line of the parameter plane but for rounding
    // give triangles without an area there: a point at the centre of one
    // would only make thinner ones, and it faces nowhere.
    let flat = |[a, b, c]: [P2; 3]| {
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        let long = distance(a, b).max(distance(b, c)).max(distance(c, a));
        area.abs() <= 1e-9 * long * long
    };
    let sign = if face.same_sense { 1.0 } else { -1.0 };
    let budget = 50_000usize;
    let floor = 1e-2 * o.chord;
    let mut worst = 0.0f64;
    for _round in 0..64 {
        let mut bad: Vec<P2> = Vec::new();
        worst = 0.0;
        for t in 0..cdt.tris.len() {
            if !cdt.alive[t] || !region_in.get(&cdt.region[t]).copied().unwrap_or(false) {
                continue;
            }
            let [a, b, c] = cdt.tris[t].map(|v| point_of(&what, &interior, out, v));
            let q = centroid(&cdt, t);
            let uv = unscale(q);
            let Some((sp, sn)) = surface_at(s, periods, uv[0], uv[1]) else {
                continue;
            };
            let d = (sp - (a + b + c) * (1.0 / 3.0)).length();
            worst = worst.max(d);
            let normal = (b - a).cross(c - a);
            let turn = angle_between(normal, sn * nsign);
            let long = o
                .max_edge
                .is_some_and(|l| (b - a).length().max((c - b).length()).max((a - c).length()) > l);
            // a triangle far below the chord is not split again: near a
            // singular point of the surface its normal is noise
            let tiny = (b - a).length().max((c - b).length()).max((a - c).length()) < floor;
            if !tiny
                && !flat(cdt.tris[t].map(|v| cdt.points[v]))
                && (d > o.chord || long || turn > o.angle_deg)
            {
                bad.push(q);
            }
        }
        if bad.is_empty() || cdt.points.len() > budget {
            break;
        }
        let mut added = 0;
        for q in bad {
            if let Ok(v) = cdt.insert(q) {
                if what.len() <= v {
                    what.resize(v + 1, (usize::MAX, [0.0; 2]));
                }
                what[v] = (usize::MAX, unscale(q));
                added += 1;
            }
        }
        if added == 0 {
            break;
        }
    }
    // 7. the triangles, oriented to the face's outside; a triangle turned
    // against the others is a fold of the parametrisation
    let mut tris: Vec<[usize; 3]> = Vec::new();
    for t in 0..cdt.tris.len() {
        if cdt.alive[t] && region_in.get(&cdt.region[t]).copied().unwrap_or(false) {
            tris.push(cdt.tris[t]);
        }
    }
    if tris.is_empty() {
        return Err("no triangle lies inside its loops".into());
    }
    let expected = |p: P2| surface_at(s, periods, p[0], p[1]).map(|x| x.1 * nsign);
    let mut folds = 0usize;
    for t in &tris {
        let [a, b, c] = t.map(|v| point_of(&what, &interior, out, v));
        let [pa, pb, pc] = t.map(|v| cdt.points[v]);
        let q = unscale([(pa[0] + pb[0] + pc[0]) / 3.0, (pa[1] + pb[1] + pc[1]) / 3.0]);
        let n = (b - a).cross(c - a);
        let tiny = (b - a).length().max((c - b).length()).max((a - c).length()) < floor;
        if !tiny && !flat([pa, pb, pc]) && expected(q).is_some_and(|m| n.dot(m) < 0.0) {
            folds += 1;
        }
    }
    let keep = sign == nsign;
    if folds > 0 {
        return Err(format!(
            "{folds} of its {} triangles fold over in its parameter plane",
            tris.len()
        ));
    }
    // 8. into the tessellation
    let mut id_of: HashMap<(u8, usize), usize> = HashMap::default();
    for t in tris {
        let mut ids = [0usize; 3];
        let mut uvs = [[0.0; 2]; 3];
        for k in 0..3 {
            let v = t[k];
            let (id, uv) = what[v];
            uvs[k] = uv;
            ids[k] = if id < out.points.len() {
                id
            } else {
                // a cut-line point is one point on both sides of the cut
                let key = if id == usize::MAX { (0, v) } else { (1, id) };
                *id_of.entry(key).or_insert_with(|| {
                    let p = point_of(&what, &interior, out, v);
                    out.points.push(p);
                    out.vertex_of.push(None);
                    out.points.len() - 1
                })
            };
        }
        if !keep {
            ids.swap(1, 2);
            uvs.swap(1, 2);
        }
        out.triangles.push(ids);
        out.uv.push(uvs);
        out.face_of.push(f);
    }
    out.deviation[f] = worst;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step::read_step;

    fn fixture(path: &str) -> StepBrep {
        let p = format!("{}/../../test-fixtures/{path}", env!("CARGO_MANIFEST_DIR"));
        read_step(&std::fs::read(&p).unwrap()).unwrap()
    }

    fn diagonal(b: &StepBrep) -> f64 {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for e in &b.edges {
            for p in e.ends {
                for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                    lo[k] = lo[k].min(c);
                    hi[k] = hi[k].max(c);
                }
            }
        }
        (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt()
    }

    fn volume(t: &Tessellation, tris: impl Iterator<Item = usize>) -> f64 {
        tris.map(|k| {
            let [a, b, c] = t.triangles[k].map(|i| t.points[i]);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
    }

    // Keep rule (SW-18): the tessellation of every public STEP fixture is
    // closed (every triangle edge used twice), no face is refused, every
    // triangle carries a face of the file and every corner (u, v) that
    // evaluates to its point, and no triangle centre is farther from its
    // face than the chord. Breaks when a CAD edge is cut twice (once per
    // face), when a full circle starts at its curve's origin instead of its
    // vertex, when a cut line of a band gets two sets of points, or when a
    // periodic B-spline is evaluated outside its domain (the heat
    // exchanger's face 38 then folds), or when the holes of a full
    // cylinder lie a turn away from its outer loop, or when a triangle
    // of boundary points on one parameter line refuses a whole face (the heat exchanger's faces 47 and 38 cut at 10
    // degrees). No other test tessellates.
    #[test]
    fn the_fixtures_tessellate_closed_with_faces_and_parameters() {
        for (name, chord, angle) in [
            ("block-bench/elbow.step", 2e-3, 30.0),
            ("block-bench/barrel_chamber.step", 2e-3, 30.0),
            ("block-bench/split_chamber.step", 2e-3, 30.0),
            ("heat-exchanger/SHELL_TUBE_HX.step", 2e-3, 30.0),
            ("block-bench/elbow.step", 1e-4, 30.0),
            ("heat-exchanger/SHELL_TUBE_HX.step", 2e-4, 30.0),
            ("heat-exchanger/SHELL_TUBE_HX.step", 5e-4, 10.0),
        ] {
            let b = fixture(name);
            let d = diagonal(&b);
            let mut o = TessOptions::coarse(d);
            o.chord = chord * d;
            o.angle_deg = angle;
            let t = tessellate(&b, &[], &o);
            assert!(t.refused.is_empty(), "{name}: refused {:?}", t.refused);
            assert!(
                t.open_edges().is_empty(),
                "{name}: {} open edges",
                t.open_edges().len()
            );
            assert_eq!(t.face_of.len(), t.triangles.len());
            assert_eq!(t.uv.len(), t.triangles.len());
            for f in 0..b.faces.len() {
                assert!(t.face_of.contains(&f), "{name}: face {f} has no triangle");
                assert!(t.deviation[f] <= o.chord * (1.0 + 1e-9), "{name}: face {f}");
            }
            let mut on_edge = vec![false; t.points.len()];
            for pts in &t.edge_points {
                for &i in pts {
                    on_edge[i] = true;
                }
            }
            for (k, tri) in t.triangles.iter().enumerate() {
                let face = &b.faces[t.face_of[k]];
                let periods = TrimmedFace::periods_of(&face.surface);
                for c in 0..3 {
                    let [u, v] = t.uv[k][c];
                    let (p, _) = surface_at(&face.surface, periods, u, v).unwrap();
                    // boundary corners lie on the edge curve, which strays
                    // from the face by the file's gaps (5.9 µm in the heat
                    // exchanger); inner corners lie on the face
                    let off = (p - t.points[tri[c]]).length();
                    let gap = if t.vertex_of[tri[c]].is_some() || on_edge[tri[c]] {
                        2e-5 * d
                    } else {
                        1e-9 * d
                    };
                    assert!(off <= gap, "{name}: triangle {k} corner {c} {off:e} off");
                }
            }
        }
    }

    // Keep rule (SW-18): triangles face out of their body, so the solids
    // of the chambers enclose a positive volume, and a coarse and a fine
    // tessellation enclose the same volume within their chords. Breaks
    // when a face with a reversed sense or a surface whose normal is
    // −S_u × S_v keeps the parameter plane's orientation. The closed test
    // above passes with inward triangles.
    #[test]
    fn triangles_face_out_and_enclose_the_volume() {
        for name in [
            "block-bench/barrel_chamber.step",
            "block-bench/split_chamber.step",
        ] {
            let b = fixture(name);
            let d = diagonal(&b);
            let mut vols = Vec::new();
            for chord in [2e-3, 1e-4] {
                let mut o = TessOptions::coarse(d);
                o.chord = chord * d;
                let t = tessellate(&b, &[], &o);
                vols.push(volume(&t, 0..t.triangles.len()));
            }
            assert!(vols[0] > 0.0 && vols[1] > 0.0, "{name}: {vols:?}");
            assert!(
                (vols[0] - vols[1]).abs() <= 0.02 * vols[1],
                "{name}: {vols:?}"
            );
        }
    }

    // Keep rule (SW-18): the same file gives the same start mesh, point
    // for point and triangle for triangle, because patch maps name facets
    // by number. Breaks when the tessellator's output depends on a hash
    // map's iteration order (a random hasher seed per map).
    #[test]
    fn the_same_file_gives_the_same_start_mesh() {
        let b = fixture("heat-exchanger/SHELL_TUBE_HX.step");
        let opts = TessOptions::coarse(diagonal(&b));
        let first = tessellate(&b, &[], &opts);
        for _ in 0..3 {
            let again = tessellate(&b, &[], &opts);
            assert_eq!(again.triangles, first.triangles);
            assert_eq!(again.face_of, first.face_of);
            assert!(
                again
                    .points
                    .iter()
                    .zip(&first.points)
                    .all(|(a, b)| a.x == b.x && a.y == b.y && a.z == b.z)
            );
        }
    }

    // Keep rule (SW-18): a CAD edge shared by two faces is cut once: each
    // piece of it is an edge of exactly one triangle of each face, and its
    // ends are the vertices. Breaks when a face cuts its own copy of an
    // edge; the closed test would still pass if both cuts happened to
    // coincide (a straight edge).
    #[test]
    fn every_shared_edge_is_cut_once_for_both_faces() {
        let b = fixture("heat-exchanger/SHELL_TUBE_HX.step");
        let t = tessellate(&b, &[], &TessOptions::coarse(diagonal(&b)));
        let mut by_edge: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
        for (k, tri) in t.triangles.iter().enumerate() {
            for i in 0..3 {
                let (a, c) = (tri[i], tri[(i + 1) % 3]);
                by_edge
                    .entry((a.min(c), a.max(c)))
                    .or_default()
                    .push(t.face_of[k]);
            }
        }
        let mut checked = 0;
        for (e, edge) in b.edges.iter().enumerate() {
            if edge.faces.len() != 2 {
                continue;
            }
            let pts = &t.edge_points[e];
            assert!(pts.len() >= 2, "edge {e}");
            assert!(t.vertex_of[pts[0]].is_some() && t.vertex_of[pts[pts.len() - 1]].is_some());
            for w in pts.windows(2) {
                let mut faces = by_edge[&(w[0].min(w[1]), w[0].max(w[1]))].clone();
                faces.sort_unstable();
                let mut want = edge.faces.clone();
                want.sort_unstable();
                assert_eq!(faces, want, "edge {e}");
            }
            checked += 1;
        }
        assert!(checked > 100, "{checked}");
    }
}
