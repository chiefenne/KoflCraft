//! The part as the cut sees it: its walls with layers as a body with a
//! signed distance, and the planes of its patches without layers.

use mesh_cut::cut::{FEATURE_COS, ImplicitBody, chord_point, feature_point};
use mesh_cut::geometry::{add, cross, dot, norm, scale, sub};
use mesh_cut::layers::{Foot, Rim, WallBody};
use mesh_query::{Surface, closest_on_triangle};
use std::collections::{BTreeMap, HashMap};

type P3 = [f64; 3];

/// Normals that differ by less than this (cosine; 0.5°) are one plane.
const FLAT: f64 = 0.999_96;
/// A wall with layers that leaves the plane of a patch without layers at a
/// smaller angle than this (sine; 15°) leaves its layers no room to end.
const GRAZING: f64 = 0.26;

/// A closed triangle surface with the patch of every triangle, its normals
/// out of the fluid.
pub struct Input<'a> {
    pub vertices: &'a [P3],
    pub triangles: &'a [[usize; 3]],
    /// Patch of every triangle, an index into `names`.
    pub patch: &'a [usize],
    pub names: &'a [String],
    /// The patches that take no wall layers.
    pub bare: &'a [bool],
}

/// A connected flat piece of a patch without layers.
#[derive(Debug, Clone)]
pub struct Plane {
    pub patch: usize,
    pub point: P3,
    /// Out of the fluid.
    pub normal: P3,
    /// Its border, as segments in its own plane.
    outline: Vec<[P3; 2]>,
    /// Its triangles.
    faces: Vec<usize>,
    /// The whole part lies on one side of it.
    pub whole: bool,
    /// How far the cut reaches beyond the border of the patch.
    reach: f64,
}

impl Plane {
    /// Height over the plane, out of the fluid.
    pub fn height(&self, x: P3) -> f64 {
        dot(sub(x, self.point), self.normal)
    }

    /// Distance of `x` from the patch, measured along the plane.
    fn beside(&self, tris: &dyn Fn(usize) -> [P3; 3], x: P3) -> f64 {
        let p = sub(x, scale(self.normal, self.height(x)));
        let to = |t: &[P3; 3]| norm(sub(p, closest_on_triangle(p, t)));
        if (self.faces.iter()).any(|&f| to(&tris(f)) <= 1e-9 * self.reach) {
            return 0.0;
        }
        (self.outline.iter())
            .map(|s| to(&[s[0], s[1], s[1]]))
            .fold(f64::INFINITY, f64::min)
    }
}

/// The space in front of a patch without layers, to cut away.
pub struct InFront<'a> {
    pub plane: &'a Plane,
    pub part: &'a Part,
}

impl ImplicitBody for InFront<'_> {
    fn value(&self, x: P3) -> f64 {
        let h = -self.plane.height(x);
        if self.plane.whole || h > 0.0 {
            return h;
        }
        h.max(self.plane.beside(&|f| self.part.source(f), x) - self.plane.reach)
    }
}

/// The part.
pub struct Part {
    source: Vec<[P3; 3]>,
    /// All of its surface.
    closed: Surface,
    /// The walls with layers, continued beyond the patches without layers;
    /// the normals point into the fluid.
    walls: Surface,
    /// Patch of every triangle of `walls`, an index into `layered`.
    wall_patch: Vec<usize>,
    edge_normal: HashMap<(u32, u32), P3>,
    corner_normal: Vec<P3>,
    /// The patches with layers.
    pub layered: Vec<usize>,
    pub planes: Vec<Plane>,
    rims: Vec<Rim>,
    /// Borders between two patches in one wall that are no closed line: the
    /// layers are not split along them.
    pub open_rims: usize,
}

fn unit(v: P3) -> P3 {
    let l = norm(v);
    if l > 0.0 { scale(v, 1.0 / l) } else { v }
}

fn area(t: &[P3; 3]) -> P3 {
    scale(cross(sub(t[1], t[0]), sub(t[2], t[0])), 0.5)
}

fn ordered(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

impl Part {
    /// Reads the part. `ahead` is how far the background reaches beyond it.
    pub fn new(input: &Input<'_>, ahead: f64) -> Result<Self, String> {
        let (v, t) = (input.vertices, input.triangles);
        let source: Vec<[P3; 3]> = t.iter().map(|t| t.map(|i| v[i])).collect();
        let normal: Vec<P3> = source.iter().map(|t| unit(area(t))).collect();
        let bare = |f: usize| input.bare[input.patch[f]];
        // the triangle on the other side of each directed edge
        let mut across: HashMap<(usize, usize), usize> = HashMap::new();
        for (f, t) in t.iter().enumerate() {
            for k in 0..3 {
                across.insert((t[(k + 1) % 3], t[k]), f);
            }
        }
        let size = norm(sub(
            v.iter().fold([f64::MIN; 3], |m, p| {
                std::array::from_fn(|i| m[i].max(p[i]))
            }),
            v.iter().fold([f64::MAX; 3], |m, p| {
                std::array::from_fn(|i| m[i].min(p[i]))
            }),
        ));
        let (planes, plane_of) = planes(input, &source, &normal, &across, size, ahead)?;
        let closed = Surface::indexed(
            v.to_vec(),
            t.iter().map(|t| t.map(|i| i as u32)).collect(),
            0,
        );

        // the walls with layers, turned, and their strips
        let layered: Vec<usize> = (0..input.names.len())
            .filter(|&p| !input.bare[p] && input.patch.contains(&p))
            .collect();
        if layered.is_empty() {
            return Err("no patch of the part takes wall layers; mesher.core hex_cut needs at least one wall with layers".into());
        }
        let index = |p: usize| layered.binary_search(&p).unwrap_or(0);
        let mut points: Vec<P3> = v.to_vec();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut wall_patch = Vec::new();
        // per wall point and plane: the way on beyond the plane
        let mut on: BTreeMap<(usize, usize), (P3, usize)> = BTreeMap::new();
        let mut strips = Vec::new();
        for (f, tri) in t.iter().enumerate().filter(|x| !bare(x.0)) {
            tris.push([tri[0] as u32, tri[2] as u32, tri[1] as u32]);
            wall_patch.push(index(input.patch[f]));
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let Some(&g) = across.get(&(a, b)) else {
                    return Err("the surface of the part is not closed".into());
                };
                let Some(p) = plane_of[g] else { continue };
                // within the wall, square to the edge, out of the triangle
                let d = unit(cross(sub(v[b], v[a]), normal[f]));
                let up = dot(d, planes[p].normal);
                if up < GRAZING {
                    return Err(format!(
                        "{} takes no wall layers and {} beside it does, but the two meet too flat for the layers to end there; give both layers, or none to both",
                        input.names[planes[p].patch], input.names[input.patch[f]]
                    ));
                }
                strips.push((a, b, p, index(input.patch[f])));
                for q in [a, b] {
                    let e = on
                        .entry((q, p))
                        .or_insert(([0.0; 3], index(input.patch[f])));
                    e.0 = add(e.0, scale(d, 1.0 / up));
                }
            }
        }
        let mut beyond: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        let mut steps: BTreeMap<usize, Vec<(usize, P3, usize)>> = BTreeMap::new();
        for (&(q, p), &(d, patch)) in &on {
            let d = scale(d, ahead / dot(d, planes[p].normal));
            points.push(add(v[q], d));
            beyond.insert((q, p), points.len() as u32 - 1);
            steps.entry(q).or_default().push((p, d, patch));
        }
        let mut add_tri = |t: [u32; 3], patch: usize| {
            tris.push(t);
            wall_patch.push(patch);
        };
        for (a, b, p, patch) in strips {
            // (the wall triangle, turned, runs from b to a)
            let (c, d) = (beyond[&(a, p)], beyond[&(b, p)]);
            add_tri([a as u32, b as u32, d], patch);
            add_tri([a as u32, d, c], patch);
        }
        // where two such planes meet on a wall, the corner between the strips
        for (&q, s) in &steps {
            if let [(p0, d0, patch), (p1, d1, _)] = s[..] {
                let n = s_normal(&t, &normal, q, &bare);
                points.push(add(v[q], add(d0, d1)));
                let c = points.len() as u32 - 1;
                let (a, b) = (beyond[&(q, p0)], beyond[&(q, p1)]);
                let (a, b) = if dot(cross(d0, d1), n) < 0.0 {
                    (a, b)
                } else {
                    (b, a)
                };
                add_tri([q as u32, a, c], patch);
                add_tri([q as u32, c, b], patch);
            }
        }
        let walls = Surface::indexed(points, tris, 0);
        let (edge_normal, corner_normal) = pseudo_normals(&walls);
        let (rims, open_rims) = rims(input, &normal, &across);
        Ok(Self {
            source,
            closed,
            walls,
            wall_patch,
            edge_normal,
            corner_normal,
            layered,
            planes,
            rims,
            open_rims,
        })
    }

    fn source(&self, f: usize) -> [P3; 3] {
        self.source[f]
    }

    /// Whether a ball about `x` reaches the part.
    pub fn reaches(&self, x: P3, radius: f64) -> bool {
        self.closed.signed_distance_clean(x) < 1.001 * radius
    }

    fn normal_at(&self, x: P3) -> Option<P3> {
        self.walls.bvh().closest(x).map(|c| c.normal)
    }

    fn distance(&self, x: P3) -> f64 {
        self.walls
            .bvh()
            .closest(x)
            .map_or(f64::INFINITY, |c| c.distance)
    }

    /// The normal that tells the side of a point whose nearest wall point
    /// is `p` on triangle `t`: of the triangle, or the mean over the
    /// triangles at the edge or the corner, weighted with their angles
    /// (Baerentzen & Aanaes 2005).
    fn side_normal(&self, t: usize, p: P3, face: P3) -> P3 {
        let ids = self.walls.triangles[t];
        let c = self.walls.corners(t);
        let l = (0..3)
            .map(|k| norm(sub(c[(k + 1) % 3], c[k])))
            .fold(0.0, f64::max);
        let near = 1e-9 * l;
        for k in 0..3 {
            if norm(sub(p, c[k])) <= near {
                return self.corner_normal[ids[k] as usize];
            }
        }
        for k in 0..3 {
            let (a, b) = (c[k], c[(k + 1) % 3]);
            if norm(cross(sub(p, a), unit(sub(b, a)))) <= near {
                return self.edge_normal[&ordered(ids[k], ids[(k + 1) % 3])];
            }
        }
        face
    }
}

/// The mean normal, out of the fluid, of the walls with layers at a point.
fn s_normal(t: &[[usize; 3]], normal: &[P3], q: usize, bare: &dyn Fn(usize) -> bool) -> P3 {
    (t.iter().enumerate())
        .filter(|(f, tri)| tri.contains(&q) && !bare(*f))
        .fold([0.0; 3], |s, (f, _)| add(s, normal[f]))
}

fn pseudo_normals(s: &Surface) -> (HashMap<(u32, u32), P3>, Vec<P3>) {
    let mut edges: HashMap<(u32, u32), P3> = HashMap::new();
    let mut corners = vec![[0.0; 3]; s.vertices.len()];
    for (t, ids) in s.triangles.iter().enumerate() {
        let c = s.corners(t);
        let n = unit(area(&c));
        for k in 0..3 {
            let e = edges
                .entry(ordered(ids[k], ids[(k + 1) % 3]))
                .or_insert([0.0; 3]);
            *e = add(*e, n);
            let (u, w) = (
                unit(sub(c[(k + 1) % 3], c[k])),
                unit(sub(c[(k + 2) % 3], c[k])),
            );
            let angle = dot(u, w).clamp(-1.0, 1.0).acos();
            let at = &mut corners[ids[k] as usize];
            *at = add(*at, scale(n, angle));
        }
    }
    (edges, corners)
}

/// The connected flat pieces of the patches without layers, and for every
/// triangle the piece it belongs to.
#[allow(clippy::type_complexity)]
fn planes(
    input: &Input<'_>,
    source: &[[P3; 3]],
    normal: &[P3],
    across: &HashMap<(usize, usize), usize>,
    size: f64,
    ahead: f64,
) -> Result<(Vec<Plane>, Vec<Option<usize>>), String> {
    let t = input.triangles;
    let mut of: Vec<Option<usize>> = vec![None; t.len()];
    let mut out: Vec<Plane> = Vec::new();
    for start in 0..t.len() {
        let patch = input.patch[start];
        if of[start].is_some() || !input.bare[patch] {
            continue;
        }
        let id = out.len();
        of[start] = Some(id);
        let (mut faces, mut next) = (vec![start], 0);
        while next < faces.len() {
            let f = faces[next];
            next += 1;
            for k in 0..3 {
                if let Some(&g) = across.get(&(t[f][k], t[f][(k + 1) % 3]))
                    && of[g].is_none()
                    && input.patch[g] == patch
                    && dot(normal[f], normal[g]) > FLAT
                {
                    of[g] = Some(id);
                    faces.push(g);
                }
            }
        }
        let (mut n, mut c, mut all) = ([0.0; 3], [0.0; 3], 0.0);
        for &f in &faces {
            let a = area(&source[f]);
            let m = source[f].iter().fold([0.0; 3], |s, &p| add(s, p));
            n = add(n, a);
            c = add(c, scale(m, norm(a) / 3.0));
            all += norm(a);
        }
        let mut plane = Plane {
            patch,
            point: scale(c, 1.0 / all),
            normal: unit(n),
            outline: Vec::new(),
            faces,
            whole: false,
            reach: 0.5 * ahead,
        };
        let off = (plane.faces.iter())
            .flat_map(|&f| source[f])
            .map(|p| plane.height(p).abs())
            .fold(0.0, f64::max);
        if off > 1e-5 * size {
            return Err(format!(
                "{} takes no wall layers and is not flat; mesher.core hex_cut cuts only flat patches without layers so far. Give it layers, or take mesher.core median_dual",
                input.names[patch]
            ));
        }
        for &f in &plane.faces {
            for k in 0..3 {
                let (a, b) = (t[f][k], t[f][(k + 1) % 3]);
                if across.get(&(a, b)).is_none_or(|&g| of[g] != Some(id)) {
                    plane.outline.push([input.vertices[a], input.vertices[b]]);
                }
            }
        }
        plane.whole = (input.vertices.iter()).all(|&p| plane.height(p) <= 1e-5 * size);
        out.push(plane);
    }
    // a cut in front of a patch must not take a part of the fluid
    for p in out.iter().filter(|p| !p.whole) {
        let low = 1e-5 * size;
        let step = 0.25 * p.reach;
        for (f, tri) in source.iter().enumerate() {
            let h = tri.map(|x| p.height(x));
            if p.faces.contains(&f) || h.iter().all(|&h| h <= low) || h.iter().all(|&h| h >= ahead)
            {
                continue;
            }
            // points spread over the triangle
            let l = (0..3)
                .map(|k| norm(sub(tri[(k + 1) % 3], tri[k])))
                .fold(0.0, f64::max);
            let n = ((l / step).ceil() as usize).clamp(1, 400);
            for i in 0..=n {
                for j in 0..=n - i {
                    let (u, w) = (i as f64 / n as f64, j as f64 / n as f64);
                    let x = add(
                        scale(tri[0], 1.0 - u - w),
                        add(scale(tri[1], u), scale(tri[2], w)),
                    );
                    let h = p.height(x);
                    if h > low && h < ahead && p.beside(&|f| source[f], x) < p.reach {
                        return Err(format!(
                            "{} takes no wall layers, and the part goes on right in front of it (at {:.4}, {:.4}, {:.4}); mesher.core hex_cut needs free space there. Take smaller cubes (size.max), give it layers, or take mesher.core median_dual",
                            input.names[p.patch], x[0], x[1], x[2]
                        ));
                    }
                }
            }
        }
    }
    Ok((out, of))
}

/// The closed borders between two patches with layers inside one flat wall,
/// and the number of borders that do not close.
fn rims(
    input: &Input<'_>,
    normal: &[P3],
    across: &HashMap<(usize, usize), usize>,
) -> (Vec<Rim>, usize) {
    let (v, t) = (input.vertices, input.triangles);
    let mut next: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (f, tri) in t.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            let Some(&g) = across.get(&(a, b)) else {
                continue;
            };
            let (p, q) = (input.patch[f], input.patch[g]);
            if p > q && !input.bare[p] && !input.bare[q] && dot(normal[f], normal[g]) > FLAT {
                next.entry(a).or_default().push((b, f));
            }
        }
    }
    let (mut out, mut open) = (Vec::new(), 0);
    while let Some((&start, _)) = next.iter().next() {
        let (mut at, mut ring, mut n) = (start, Vec::new(), [0.0; 3]);
        let mut simple = true;
        while let Some(ends) = next.get_mut(&at) {
            simple &= ends.len() == 1;
            let Some((b, f)) = ends.pop() else { break };
            if ends.is_empty() {
                next.remove(&at);
            }
            ring.push(at);
            n = add(n, normal[f]);
            at = b;
        }
        if at != start || !simple || ring.len() < 3 {
            open += 1;
            continue;
        }
        // points on a straight piece say nothing
        let k = ring.len();
        let points: Vec<P3> = (0..k)
            .filter(|&i| {
                let [a, b, c] = [ring[(i + k - 1) % k], ring[i], ring[(i + 1) % k]].map(|i| v[i]);
                dot(unit(sub(b, a)), unit(sub(c, b))) < 1.0 - 1e-6
            })
            .map(|i| v[ring[i]])
            .collect();
        out.push(Rim {
            points,
            normal: scale(unit(n), -1.0),
        });
    }
    (out, open)
}

impl ImplicitBody for Part {
    fn value(&self, x: P3) -> f64 {
        let Some(c) = self.walls.bvh().closest(x) else {
            return f64::INFINITY;
        };
        let n = self.side_normal(c.face, c.point, c.normal);
        if dot(sub(x, c.point), n) >= 0.0 {
            c.distance
        } else {
            -c.distance
        }
    }

    fn edge_point(&self, a: P3, b: P3, fa: f64, fb: f64) -> P3 {
        if let Some(c) = self.walls.first_crossing(a, b) {
            return c.point;
        }
        add(a, scale(sub(b, a), fa / (fa - fb)))
    }

    fn project(&self, x: P3) -> Option<P3> {
        self.walls.nearest(x).map(|n| n.0)
    }

    fn wall_point(&self, ring: &[P3], centre: P3) -> Option<P3> {
        let n: Vec<P3> = (ring.iter())
            .map(|&p| self.normal_at(p).unwrap_or([0.0; 3]))
            .collect();
        if let Some(x) = feature_point(ring, &n, centre) {
            let r = (ring.iter())
                .map(|&y| norm(sub(y, centre)))
                .fold(0.0, f64::max);
            if self.distance(x) <= 1e-7 * r {
                return Some(x);
            }
        }
        self.project(centre)
    }

    fn face_point(&self, p: P3, q: P3, n: P3) -> Option<P3> {
        if let (Some(a), Some(b)) = (self.normal_at(p), self.normal_at(q))
            && dot(a, b) < FEATURE_COS
            && let Some(x) = chord_point(|y| self.distance(y), |y| self.normal_at(y), p, q, n)
            && self.distance(x) <= 1e-7 * norm(sub(q, p))
        {
            return Some(x);
        }
        // the wall where it crosses the middle of the chord at a right angle
        let e = sub(q, p);
        let l = norm(e);
        let d = cross(n, e);
        if l == 0.0 || norm(d) == 0.0 {
            return None;
        }
        let d = scale(unit(d), 0.5 * l);
        let c = scale(add(p, q), 0.5);
        let x = (self.walls.crossings(sub(c, d), add(c, d)).into_iter())
            .min_by(|a, b| (a.t - 0.5).abs().total_cmp(&(b.t - 0.5).abs()))?;
        ((x.t - 0.5).abs() > 1e-3).then_some(x.point)
    }

    fn patch(&self, x: P3) -> usize {
        self.walls
            .bvh()
            .closest(x)
            .map_or(0, |c| self.wall_patch[c.face])
    }
}

impl WallBody for Part {
    fn closest(&self, x: P3) -> Option<Foot> {
        self.walls.bvh().closest(x).map(|c| Foot {
            point: c.point,
            normal: c.normal,
        })
    }

    fn rims(&self) -> Vec<Rim> {
        self.rims.clone()
    }
}
