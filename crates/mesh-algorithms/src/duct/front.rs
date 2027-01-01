use super::*;

pub(super) struct Front {
    pub points: Vec<Vec3>,
    pub cells: Vec<Cell>,
    pub boundary: Vec<BoundaryFace>,
    pub inner: Vec<usize>,
    /// The share of the layer height at each surface vertex (see `squeeze`).
    pub scale: Vec<f64>,
    /// The surface vertex each of the points above grows from (itself for
    /// a surface vertex).
    pub wall_of: Vec<usize>,
    /// The surface vertices whose layer share drops when the layers at a
    /// surface vertex must retract: the vertex itself on a free wall, its
    /// free wall neighbours on the rim of a port, a cut or a patch without
    /// layers. A rim keeps the full stack (the cap's similarity: a cut's
    /// layer rows were placed by the sweep before this mesh was built), as
    /// in `squeeze`.
    pub yield_to: Vec<Vec<usize>>,
    pub growth: LayerGrowth,
}

/// Which rims give way where the layers do not fit.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Rims {
    /// None: the rim of a cap keeps its whole stack (the cut of a sweep
    /// fill, whose layer rows are placed before this mesh exists).
    Fixed,
    /// The rim of a cap gives way with the wall beside it (see [`squeeze`]).
    Caps,
    /// The rim of a patch without layers (a symmetry plane) gives way too,
    /// and the points of the patch follow it (see [`Planes`]).
    CapsAndPlanes,
}

/// Largest distance of a port vertex from the port plane, relative to the
/// longest extent: a few f32 roundings of the coordinates.
pub(crate) const PORT_RELATIVE_TOLERANCE: f64 = 1e-6;
/// Largest 1 - cos of the angle between two port facet normals (0.08°).
pub(crate) const PORT_NORMAL_SLACK: f64 = 1e-6;

/// The triangles that may not collide: `triangles` with every vertex copy
/// replaced by its original (`twins`, see [`advance`]), each coincident
/// pair kept once. A closed piece that never moves (`passive`, see
/// [`still_pieces`]) is left out: its side of a contact lies on the
/// layered side of the region beside it and would count as a collision
/// with it.
pub(super) fn contact_triangles(
    triangles: &[[usize; 3]],
    twins: &[usize],
    patches: &[usize],
    passive: &[usize],
) -> Vec<[usize; 3]> {
    let still = still_pieces(triangles, twins, patches, passive);
    if twins.is_empty() && still.is_empty() {
        return triangles.to_vec();
    }
    let canon = |v: usize| twins.get(v).copied().unwrap_or(v);
    let mut seen = std::collections::BTreeSet::new();
    triangles
        .iter()
        .enumerate()
        .filter(|(f, _)| !still.get(*f).copied().unwrap_or(false))
        .map(|(_, t)| t.map(canon))
        .filter(|t| {
            let mut k = *t;
            k.sort_unstable();
            seen.insert(k)
        })
        .collect()
}

/// For each facet, whether it lies on a closed piece that never moves:
/// a piece with a facet of a `passive` side (a solid region beside a
/// fluid, MD-13), without a layered facet and without vertex copies.
/// Empty when there is no such piece.
pub(super) fn still_pieces(
    triangles: &[[usize; 3]],
    twins: &[usize],
    patches: &[usize],
    passive: &[usize],
) -> Vec<bool> {
    if passive.is_empty() {
        return Vec::new();
    }
    let n = triangles.iter().flatten().max().map_or(0, |&m| m + 1);
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for t in triangles {
        let a = find(&mut parent, t[0]);
        for &v in &t[1..] {
            let b = find(&mut parent, v);
            parent[b] = a;
        }
    }
    // 0: nothing seen, 1: moves (a layered facet or a vertex copy)
    let mut moves = vec![false; n];
    for (v, &o) in twins.iter().enumerate().take(n) {
        if o != v && o < n {
            let (a, b) = (find(&mut parent, v), find(&mut parent, o));
            moves[a] = true;
            moves[b] = true;
        }
    }
    for (t, &patch) in triangles.iter().zip(patches) {
        if is_wall(patch) {
            let r = find(&mut parent, t[0]);
            moves[r] = true;
        }
    }
    // roots may have changed while marking: settle them
    let mut moving = vec![false; n];
    for (v, _) in moves.iter().enumerate().filter(|(_, m)| **m) {
        let r = find(&mut parent, v);
        moving[r] = true;
    }
    let mut named = vec![false; n];
    for (t, patch) in triangles.iter().zip(patches) {
        if passive.contains(patch) {
            named[find(&mut parent, t[0])] = true;
        }
    }
    let still: Vec<bool> = triangles
        .iter()
        .map(|t| {
            let r = find(&mut parent, t[0]);
            named[r] && !moving[r]
        })
        .collect();
    if !still.iter().any(|&s| s) {
        return Vec::new();
    }
    still
}

/// The wall layers. `twins` (empty, or the original of every surface
/// vertex) names the vertex copies of a cracked zero-thickness shell
/// (SHL-01): a copy and its original lie at one place and move as one
/// vertex, with the wall normals of both sides. `passive` names the patch
/// tags of sides on pieces that never move (see [`still_pieces`]). `giving`
/// names the rims that give way with the wall beside them. `smooth` turns
/// the directions beside concave edges (see [`growth`]).
#[allow(clippy::too_many_arguments)]
pub(super) fn advance(
    surface: &ClosedSurface,
    patches: &[usize],
    labels: &[usize],
    rims: &BTreeMap<usize, Vec<Edge>>,
    steps: &[f64],
    limit: Option<&[f64]>,
    twins: &[usize],
    passive: &[usize],
    giving: Rims,
    smooth: bool,
    keep_first: usize,
) -> Result<Front, String> {
    let original = surface.vertices();
    if !twins.is_empty() && twins.len() != original.len() {
        return Err("invalid vertex copies".into());
    }
    let canon = |v: usize| twins.get(v).copied().unwrap_or(v);
    let unify_min = |values: &mut [f64]| {
        for v in 0..values.len() {
            let c = canon(v);
            if c != v {
                let m = values[v].min(values[c]);
                values[v] = m;
                values[c] = m;
            }
        }
        for v in 0..values.len() {
            values[v] = values[canon(v)];
        }
    };
    let start: Option<Vec<f64>> = limit.map(|l| {
        let mut l = l.to_vec();
        unify_min(&mut l);
        l
    });
    let limit = start.as_deref();
    let mut points = original.to_vec();
    let mut wall_of: Vec<usize> = (0..original.len()).collect();
    let total: f64 = steps.iter().sum();
    if !total.is_finite() || steps.iter().any(|&s| !s.is_finite() || s <= 0.0) {
        return Err("layer thicknesses must be finite and positive".into());
    }
    let tol = surface.bounds().extent().max_abs_component() * 1e-10;
    let mut direction = vec![Vec3::ZERO; original.len()];
    let mut on_wall = vec![false; original.len()];
    let mut port_vertex = vec![false; original.len()];
    let mut normals = vec![Vec::<Vec3>::new(); original.len()];
    for (f, &patch) in surface.facets().iter().zip(patches) {
        if !is_wall(patch) {
            continue;
        }
        let ids = f.triangle.vertices;
        for i in 0..3 {
            let p = original[ids[i]];
            let u = original[ids[(i + 1) % 3]] - p;
            let v = original[ids[(i + 2) % 3]] - p;
            let angle = u.cross(v).length().atan2(u.dot(v));
            let inward = f.plane.normal() * -1.0;
            let groups = &mut normals[canon(ids[i])];
            if let Some(group) = groups.iter_mut().find(|v| v.dot(inward) > 0.9 * v.length()) {
                *group = *group + inward * angle;
            } else {
                groups.push(inward * angle);
            }
            on_wall[ids[i]] = true;
            on_wall[canon(ids[i])] = true;
        }
    }
    if !steps.is_empty() {
        for (i, groups) in normals.iter().enumerate() {
            // Miter sharp features by satisfying a unit normal displacement for
            // each distinct wall sector. Orthogonalization keeps prior constraints.
            let mut basis = Vec::<Vec3>::new();
            let mut fits = true;
            for group in groups {
                let normal = *group / group.length();
                let tangent = basis.iter().fold(normal, |v, &axis| v - axis * v.dot(axis));
                let residual = 1.0 - direction[i].dot(normal);
                if tangent.length() > 1e-6 && basis.len() < 3 {
                    direction[i] = direction[i] + tangent * (residual / tangent.dot(tangent));
                    basis.push(tangent / tangent.length());
                } else if residual.abs() > 1e-3 {
                    fits = false;
                    break;
                }
            }
            if !fits {
                // more wall sectors than an exact miter can serve (a wall
                // vertex on relaxed creases): the direction that serves all
                // sectors best, accepted while every sector still sees it
                match best_direction(groups) {
                    Some(d) => direction[i] = d,
                    None => {
                        let x = original[i];
                        return Err(format!(
                            "incompatible sharp wall normals at vertex {i} ({:.6}, {:.6}, {:.6}): more wall directions meet there than layers can follow; a finer size on the curved wall there helps",
                            x.x, x.y, x.z
                        ));
                    }
                }
            }
        }
        for v in 0..original.len() {
            direction[v] = direction[canon(v)];
        }
    }
    // single-precision STL: a tilted cap's corners are coplanar only to the
    // rounding of f32 coordinates
    let port_tol = surface.bounds().extent().max_abs_component() * PORT_RELATIVE_TOLERANCE;
    let mut slip_rim = vec![false; original.len()];
    let (slip_inner, slip_lines) = if steps.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        slip_patches(
            surface,
            patches,
            port_tol,
            &on_wall,
            &mut direction,
            &mut slip_rim,
            &still_pieces(
                &surface
                    .facets()
                    .iter()
                    .map(|f| f.triangle.vertices)
                    .collect::<Vec<_>>(),
                twins,
                patches,
                passive,
            ),
        )?
    };
    let mut frames: Vec<(Vec3, Vec3, f64, Vec<usize>)> = Vec::new();
    for (&id, edges) in rims {
        if edges.is_empty() || is_slip(id) {
            continue;
        }
        // one similarity per cap: a cap id may hold several planar caps
        // (the cuts of a sweep fill behind which the region has more than
        // two openings), each its own connected set of facets and rim loop
        for (cap, rim) in caps_of(surface, patches, id, edges)? {
            let ids = loop_vertices(&rim)?;
            let center = mean(original, &ids);
            let normal = surface.facets()[cap[0]].plane.normal();
            let mut radius = f64::INFINITY;
            for &(a, b) in &rim {
                let u = original[a] - center;
                let v = original[b] - center;
                radius = radius.min(v.cross(u).dot(normal) / (v - u).length());
            }
            if radius <= tol || total >= radius {
                return Err(format!("layer stack closes port {id}"));
            }
            frames.push((center, normal, radius, ids.clone()));
            for &f in &cap {
                let f = &surface.facets()[f];
                if f.plane.normal().dot(normal) < 1.0 - PORT_NORMAL_SLACK {
                    return Err("port patch must be planar and consistently oriented".into());
                }
                for &v in &f.triangle.vertices {
                    let r = original[v] - center;
                    if r.dot(normal).abs() > port_tol {
                        return Err(format!(
                            "off-plane port vertex: opening {id} has a point at ({:.6}, {:.6}, {:.6}) that lies {:.3e} off its plane (allowed {:.3e})",
                            original[v].x,
                            original[v].y,
                            original[v].z,
                            r.dot(normal).abs(),
                            port_tol
                        ));
                    }
                    // A single in-plane similarity preserves every original cap triangle.
                    direction[v] = (normal * r.dot(normal) - r) / radius;
                    port_vertex[v] = true;
                }
            }
        }
    }
    // the sideways shift a wall vertex next to a cap takes with the cap
    let mut slide = vec![Vec3::ZERO; original.len()];
    if !steps.is_empty() {
        let shift = fade_cap_shift(surface, patches, &frames, total, &normals, &port_vertex);
        for v in 0..original.len() {
            direction[v] = direction[v] + shift[v];
        }
        for v in 0..original.len() {
            direction[v] = direction[canon(v)];
            slide[v] = shift[canon(v)];
        }
    }
    let mut slid = 0;
    let mut inner: Vec<_> = (0..original.len()).collect();
    let mut cells = Vec::new();
    let mut boundary = Vec::new();
    if !steps.is_empty() {
        // At sharp edges the bisector must travel farther than either individual
        // face offset. Scale to the least normal advance of its incident walls.
        let mut projection = vec![f64::INFINITY; original.len()];
        for (f, &patch) in surface.facets().iter().zip(patches) {
            if !is_wall(patch) {
                continue;
            }
            for &v in &f.triangle.vertices {
                let c = canon(v);
                projection[c] = projection[c].min(-direction[v].dot(f.plane.normal()));
            }
        }
        // a direction that hardly advances along one of its facets (a wall
        // vertex on relaxed creases or facet noise) is replaced by the one
        // all its facets see best
        let poor: BTreeSet<usize> = (0..original.len())
            .filter(|&i| on_wall[i] && !port_vertex[i] && !slip_rim[i])
            .map(canon)
            .filter(|&c| {
                !port_vertex[c]
                    && !slip_rim[c]
                    && (projection[c] < POOR_ADVANCE
                        || (direction[c] - slide[c]).length() > LONG_MITER)
            })
            .collect();
        if !poor.is_empty() {
            let mut facing: BTreeMap<usize, Vec<Vec3>> = BTreeMap::new();
            for (f, &patch) in surface.facets().iter().zip(patches) {
                if !is_wall(patch) {
                    continue;
                }
                for &v in &f.triangle.vertices {
                    if poor.contains(&canon(v)) {
                        facing
                            .entry(canon(v))
                            .or_default()
                            .push(f.plane.normal() * -1.0);
                    }
                }
            }
            for (c, inward) in &facing {
                let (d, advance) = most_normal(inward);
                // a long miter (three sectors that nearly lie in a fan, as
                // where a sliver runs out on a kept line) travels far
                // sideways: the centre of the cone is taken when it is
                // less than half as long for the same advance
                // (the shift with a cap is not part of the miter: a wall
                // vertex beside a sharp corner of a cap keeps it, as its
                // neighbours do)
                let miter = (direction[*c] - slide[*c]).length();
                let long = miter > LONG_MITER && advance * miter > 2.0 * projection[*c].max(1e-10);
                if long || advance > projection[*c].max(1e-10) {
                    direction[*c] = d + slide[*c];
                    projection[*c] = advance;
                }
            }
            for v in 0..original.len() {
                if poor.contains(&canon(v)) {
                    direction[v] = direction[canon(v)];
                }
            }
        }
        for i in 0..original.len() {
            if on_wall[i] {
                let projection = projection[canon(i)];
                if projection <= 1e-10 || !projection.is_finite() {
                    let x = original[i];
                    return Err(format!(
                        "no common inward wall direction at vertex {i} ({:.6}, {:.6}, {:.6}): the wall folds back on itself there, so no layer direction leaves all its facets",
                        x.x, x.y, x.z
                    ));
                }
                if !port_vertex[i] {
                    direction[i] = direction[i] / projection;
                }
            }
        }
        if smooth {
            slid = slide_beside_edges(
                surface,
                patches,
                &canon,
                &normals,
                &on_wall,
                &port_vertex,
                &slip_rim,
                &slide,
                total,
                &mut direction,
            );
        }
        spread_on_lines(&slip_lines, &mut direction);
        for piece in &slip_inner {
            spread_in_plane(piece, &mut direction);
        }
        for v in 0..original.len() {
            direction[v] = direction[canon(v)];
        }
        let spread = (giving == Rims::CapsAndPlanes).then(|| direction.clone());
        free_edges_keep_their_line(surface, patches, &on_wall, &mut direction)?;
        if spread.is_some_and(|s| s != direction) {
            return Err("the free edge of a shell keeps the full height of the layers".into());
        }
    }
    let planes = Planes {
        lines: slip_lines,
        pieces: slip_inner,
    };
    if !steps.is_empty() && giving != Rims::CapsAndPlanes {
        for &(v, _, _) in &planes.lines {
            points[v] = original[v] + direction[v] * total;
        }
        for piece in &planes.pieces {
            for &v in &piece.inner {
                points[v] = original[v] + direction[v] * total;
            }
            let folds = piece.folds(original, |v| original[v] + direction[v] * total);
            if let Some(t) = folds.first() {
                let at = original[t[0]];
                return Err(format!(
                    "{} facets of a patch without layers fold where the layers meet it (one at {:.6}, {:.6}, {:.6}); a finer size there or thinner layers help",
                    folds.len(),
                    at.x,
                    at.y,
                    at.z
                ));
            }
        }
    }
    let rim_patches: BTreeMap<_, _> = rims
        .iter()
        .flat_map(|(&id, r)| r.iter().map(move |&edge| (edge, id)))
        .collect();
    let triangles: Vec<_> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    let extent = surface.bounds().extent().max_abs_component();
    let contact = contact_triangles(&triangles, twins, patches, passive);
    let still = still_pieces(&triangles, twins, patches, passive);
    let mut scale = squeeze(
        surface,
        patches,
        &triangles,
        &still,
        &contact,
        &mut direction,
        &planes,
        &on_wall,
        &port_vertex,
        &slip_rim,
        &slide,
        steps,
        limit,
        giving,
        keep_first,
    )?;
    unify_min(&mut scale);
    let stack = mesh_layers::Stack::new(steps, keep_first);
    if giving == Rims::CapsAndPlanes {
        for v in planes.points() {
            points[v] = original[v] + direction[v] * total;
        }
    }
    // a point inside a cap moves by its share of the cap's similarity
    for v in 0..original.len() {
        if port_vertex[v] && !on_wall[v] {
            points[v] = original[v] + direction[v] * (total * scale[v].clamp(0.0, 1.0));
        }
    }
    for level in 0..steps.len() {
        let displaced: Vec<_> = (0..original.len())
            .map(|i| original[i] + direction[i] * stack.distance(level + 1, scale[i]))
            .collect();
        if crate::trace_enabled()
            && let Some(&(i, j)) =
                super::intersection::collisions(&displaced, &contact, extent, 1).first()
        {
            for f in [i, j] {
                for v in contact[f] {
                    eprintln!(
                        "kofl trace: colliding facet {f} vertex {v}: at ({:.4}, {:.4}, {:.4}), direction length {:.3}, share {:.4}, sectors {}, rim {}",
                        original[v].x,
                        original[v].y,
                        original[v].z,
                        direction[v].length(),
                        scale[v],
                        normals[canon(v)].len(),
                        port_vertex[v] || slip_rim[v]
                    );
                }
            }
        }
        super::intersection::embedded(&displaced, &contact, extent)
            .map_err(|e| format!("layer {} front: {e}", level + 1))?;
        let mut next = inner.clone();
        for (i, &wall) in on_wall.iter().enumerate() {
            if wall {
                next[i] = points.len();
                points.push(displaced[i]);
                wall_of.push(i);
            }
        }
        for (i, f) in surface.facets().iter().enumerate() {
            if !is_wall(patches[i]) {
                continue;
            }
            let [a, b, c] = f.triangle.vertices;
            let owner = cells.len();
            cells.push(Cell {
                element: Element::Wedge([inner[a], inner[c], inner[b], next[a], next[c], next[b]]),
                layer: level + 1,
                region: labels[i],
            });
            if level == 0 {
                boundary.push(BoundaryFace {
                    nodes: vec![a, b, c],
                    patch: patches[i],
                    owner,
                });
            }
            for (a, b) in edges([a, b, c]) {
                if let Some(&patch) = rim_patches.get(&(a, b)) {
                    boundary.push(BoundaryFace {
                        nodes: vec![inner[b], inner[a], next[a], next[b]],
                        patch,
                        owner,
                    });
                }
            }
        }
        inner = next;
    }
    if giving == Rims::CapsAndPlanes {
        // a point of a plane has the share of its rim: a caller that wants
        // less there asks the rim for less
        for (v, rim) in planes.nearest_rims(&on_wall) {
            scale[v] = rim.iter().map(|&u| scale[u]).fold(1.0, f64::min);
        }
    }
    // the share of its height the first cell keeps at a wall vertex
    let first_share = |v: usize| {
        if steps.is_empty() {
            1.0
        } else {
            stack.height(1, scale[v]) / steps[0]
        }
    };
    let growth = LayerGrowth {
        smooth,
        kept_first: stack.kept(),
        first_thinner: (0..original.len())
            .filter(|&v| on_wall[v] && first_share(v) < 1.0 - 1e-12)
            .count(),
        least_first_share: (0..original.len())
            .filter(|&v| on_wall[v])
            .map(first_share)
            .fold(1.0, f64::min),
        ..growth_of(surface, patches, &on_wall, &scale, slid)
    };
    let free = |v: usize| on_wall[v] && !port_vertex[v] && !slip_rim[v];
    let mut yield_to: Vec<Vec<usize>> = (0..original.len())
        .map(|v| if free(v) { vec![v] } else { Vec::new() })
        .collect();
    for (f, &patch) in surface.facets().iter().zip(patches) {
        if !is_wall(patch) {
            continue;
        }
        for (a, b) in edges(f.triangle.vertices) {
            for (u, w) in [(a, b), (b, a)] {
                if on_wall[u] && !free(u) && free(w) && !yield_to[u].contains(&w) {
                    yield_to[u].push(w);
                }
            }
        }
    }
    Ok(Front {
        points,
        cells,
        boundary,
        inner,
        scale,
        wall_of,
        yield_to,
        growth,
    })
}

/// How far the slide of a mitre reaches along the wall, in layer stacks
/// (it falls to 1/e there): measured in research/smooth-layer-growth.md.
const SLIDE_REACH: f64 = 1.5;

/// Adds the slide of the mitres to the directions beside sharp edges (see
/// [`growth`]) and gives the number of vertices it turned.
#[allow(clippy::too_many_arguments)]
fn slide_beside_edges(
    surface: &ClosedSurface,
    patches: &[usize],
    canon: &dyn Fn(usize) -> usize,
    normals: &[Vec<Vec3>],
    on_wall: &[bool],
    port_vertex: &[bool],
    slip_rim: &[bool],
    slide: &[Vec3],
    total: f64,
    direction: &mut [Vec3],
) -> usize {
    let points = surface.vertices();
    let triangles: Vec<_> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices.map(canon))
        .collect();
    let fixed: Vec<bool> = (0..points.len())
        .map(|v| !on_wall[v] || port_vertex[v] || slip_rim[v] || slide[v] != Vec3::ZERO)
        .collect();
    let source: Vec<bool> = (0..points.len())
        .map(|v| {
            canon(v) == v && normals[v].len() > 1 && on_wall[v] && !port_vertex[v] && !slip_rim[v]
        })
        .collect();
    let shift = growth::spread_slide(
        &growth::Wall {
            points,
            triangles: &triangles,
            patches,
            normals,
        },
        direction,
        &source,
        &fixed,
        SLIDE_REACH * total,
    );
    let mut advance = vec![f64::INFINITY; points.len()];
    for ((t, f), &patch) in triangles.iter().zip(surface.facets()).zip(patches) {
        if is_wall(patch) {
            for &v in t {
                advance[v] = advance[v].min(-(direction[v] + shift[v]).dot(f.plane.normal()));
            }
        }
    }
    let mut turned = 0;
    for v in 0..points.len() {
        if shift[v] != Vec3::ZERO && advance[v].is_finite() && advance[v] > POOR_ADVANCE {
            direction[v] = (direction[v] + shift[v]) / advance[v];
            turned += 1;
        }
    }
    turned
}

/// What became of the layer heights, for the evidence.
fn growth_of(
    surface: &ClosedSurface,
    patches: &[usize],
    on_wall: &[bool],
    scale: &[f64],
    sliding: usize,
) -> LayerGrowth {
    let points = surface.vertices();
    let (mut sum, mut area, mut largest_step) = (0.0, 0.0, 0.0_f64);
    for (f, &patch) in surface.facets().iter().zip(patches) {
        if !is_wall(patch) {
            continue;
        }
        let t = f.triangle.vertices;
        let [a, b, c] = t.map(|v| points[v]);
        let twice = (b - a).cross(c - a).length();
        area += twice;
        sum += twice * t.iter().map(|&v| scale[v]).sum::<f64>() / 3.0;
        for (u, v) in edges(t) {
            largest_step = largest_step.max((scale[u] - scale[v]).abs());
        }
    }
    let shares = || (0..points.len()).filter(|&v| on_wall[v]).map(|v| scale[v]);
    LayerGrowth {
        smooth: false,
        kept_first: 0,
        first_thinner: 0,
        least_first_share: 1.0,
        vertices: shares().count(),
        squeezed: shares().filter(|&s| s < 1.0).count(),
        sliding,
        mean_share: if area > 0.0 { sum / area } else { 1.0 },
        least_share: shares().fold(1.0, f64::min),
        largest_step,
    }
}

/// One planar cap: its facets and its rim edges.
type Cap = (Vec<usize>, Vec<Edge>);

/// Distance from a cap plane, in layer stacks, over which the wall layers
/// take the cap's sideways shift.
const CAP_FADE: f64 = 4.0;

/// The wall layers next to a cap take its sideways shift, fading out.
/// The cap's similarity moves a rim vertex x by (c - x) / r per unit
/// height (in the cap plane): along the wall's normal by one, and, where
/// the rim is not a circle about c, also along the wall (up to one at a
/// square's corners). A wall vertex next to the rim moves along the
/// normal only, so the layer prisms between the rim and the next wall
/// vertices shear by that sideways shift over one wall edge, and thin
/// scaffold tetrahedra there turn over (the square cuts of a sweep fill).
/// Each wall vertex reached from the rim over wall edges within
/// `CAP_FADE` layer stacks of the plane, on walls across the plane, takes
/// the tangential part of the similarity at its place, times a smoothstep
/// from one at the plane to zero at that distance. The part along the wall
/// normals is taken out, so the layer heights do not change. Returns the
/// shift of every vertex; it is no part of a vertex's miter (beside a
/// corner of a cap sharper than 39° it is longer than `LONG_MITER`, and
/// a vertex that lost it there for that length stood still between
/// neighbours that slid).
fn fade_cap_shift(
    surface: &ClosedSurface,
    patches: &[usize],
    frames: &[(Vec3, Vec3, f64, Vec<usize>)],
    total: f64,
    normals: &[Vec<Vec3>],
    port_vertex: &[bool],
) -> Vec<Vec3> {
    let points = surface.vertices();
    let mut neighbours: Vec<Vec<usize>> = vec![Vec::new(); points.len()];
    for (f, &patch) in surface.facets().iter().zip(patches) {
        if !is_wall(patch) {
            continue;
        }
        for (a, b) in edges(f.triangle.vertices) {
            neighbours[a].push(b);
            neighbours[b].push(a);
        }
    }
    let reach = CAP_FADE * total;
    let mut shift = vec![Vec3::ZERO; points.len()];
    for (center, normal, radius, rim) in frames {
        let (c, n, r) = (*center, *normal, *radius);
        let mut seen: BTreeSet<usize> = rim.iter().copied().collect();
        let mut stack: Vec<usize> = rim.clone();
        while let Some(v) = stack.pop() {
            for &w in &neighbours[v] {
                if port_vertex[w] || !seen.insert(w) {
                    continue;
                }
                let x = points[w];
                let s = (c - x).dot(n);
                if !(0.0..reach).contains(&s) {
                    continue;
                }
                // walls across the plane only (not a wall the plane runs along)
                let basis: Vec<Vec3> = normals[w].iter().map(|g| *g / g.length()).collect();
                if basis.is_empty()
                    || basis.len() >= 3
                    || basis.iter().any(|g| g.dot(n).abs() > 0.3)
                {
                    continue;
                }
                let d = x - c;
                let mut t = (n * d.dot(n) - d) / r;
                // keep the motion along every wall normal (orthonormalised)
                let mut axes: Vec<Vec3> = Vec::new();
                for g in &basis {
                    let a = axes.iter().fold(*g, |v, &e| v - e * v.dot(e));
                    if a.length() > 1e-6 {
                        axes.push(a / a.length());
                    }
                }
                for e in &axes {
                    t = t - *e * t.dot(*e);
                }
                let u = s / reach;
                let weight = 1.0 - u * u * (3.0 - 2.0 * u);
                shift[w] = shift[w] + t * weight;
                stack.push(w);
            }
        }
    }
    shift
}

/// The caps of the cap id `id`: each connected set of its facets (over
/// shared edges) with the rim edges on it. A cap id usually holds one cap;
/// the region behind the cuts of a sweep fill can hold several under one
/// id. Two caps of one id that touch at a vertex are refused.
fn caps_of(
    surface: &ClosedSurface,
    patches: &[usize],
    id: usize,
    rim: &[Edge],
) -> Result<Vec<Cap>, String> {
    let facets: Vec<usize> = (0..patches.len()).filter(|&f| patches[f] == id).collect();
    if facets.is_empty() {
        return Err("missing port facets".into());
    }
    let mut parent: Vec<usize> = (0..facets.len()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut by_edge = BTreeMap::<Edge, usize>::new();
    for (k, &f) in facets.iter().enumerate() {
        for (a, b) in edges(surface.facets()[f].triangle.vertices) {
            let e = (a.min(b), a.max(b));
            if let Some(&j) = by_edge.get(&e) {
                let (ra, rb) = (root(&mut parent, k), root(&mut parent, j));
                parent[ra] = rb;
            } else {
                by_edge.insert(e, k);
            }
        }
    }
    let mut group = BTreeMap::<usize, usize>::new();
    let mut caps: Vec<Cap> = Vec::new();
    let mut cap_of_vertex = BTreeMap::<usize, usize>::new();
    for (k, &f) in facets.iter().enumerate() {
        let r = root(&mut parent, k);
        let next = caps.len();
        let c = *group.entry(r).or_insert(next);
        if c == next {
            caps.push((Vec::new(), Vec::new()));
        }
        caps[c].0.push(f);
        for &v in &surface.facets()[f].triangle.vertices {
            if *cap_of_vertex.entry(v).or_insert(c) != c {
                return Err(format!("two caps of patch {id} touch at a vertex"));
            }
        }
    }
    for &(a, b) in rim {
        let c = *cap_of_vertex
            .get(&a)
            .ok_or("a port rim edge is not on a port facet")?;
        caps[c].1.push((a, b));
    }
    Ok(caps)
}

/// The free edges of a zero-thickness shell (where its two sides meet back
/// to back) keep their line, so the shell keeps its outline and area: a
/// vertex inside a straight free edge slides along it, a free-edge corner
/// stays, and where a free edge meets a layered wall, the wall's layer
/// direction there is turned along the free edge.
fn free_edges_keep_their_line(
    surface: &ClosedSurface,
    patches: &[usize],
    on_wall: &[bool],
    direction: &mut [Vec3],
) -> Result<(), String> {
    let facets = surface.facets();
    let original = surface.vertices();
    let mut by_edge = BTreeMap::<Edge, usize>::new();
    let mut tangents = BTreeMap::<usize, Vec<Vec3>>::new();
    for (f, facet) in facets.iter().enumerate() {
        if !is_slip(patches[f]) {
            continue;
        }
        for (a, b) in edges(facet.triangle.vertices) {
            match by_edge.remove(&(b, a)) {
                Some(g)
                    if facet.plane.normal().dot(facets[g].plane.normal())
                        < -1.0 + PORT_NORMAL_SLACK =>
                {
                    let t = original[b] - original[a];
                    let t = t / t.length();
                    tangents.entry(a).or_default().push(t);
                    tangents.entry(b).or_default().push(t * -1.0);
                }
                Some(_) => {}
                None => {
                    by_edge.insert((a, b), f);
                }
            }
        }
    }
    for (v, t) in tangents {
        let d = direction[v];
        direction[v] = match t[..] {
            [t0] if on_wall[v] => {
                let along = d.dot(t0);
                if d.dot(d) == 0.0 {
                    d
                } else if along <= 0.3 * d.length() {
                    return Err(
                        "a free edge of a shell meets a layered wall at too shallow an angle for the layers to follow it"
                            .into(),
                    );
                } else {
                    t0 * (d.dot(d) / along)
                }
            }
            [t0, t1] if !on_wall[v] && t0.cross(t1).length() < 1e-6 => t0 * d.dot(t0),
            _ => Vec3::ZERO,
        };
    }
    Ok(())
}

/// A connected piece of a wall patch without layers: its plane normal, or
/// for a gently curved piece (the cut of an opening slab, see
/// [`super::opening_slab`]) the unit normal at each of its vertices, its
/// inner vertices and its facets.
struct SlipPatch {
    normal: Vec3,
    /// Empty for a planar piece.
    normals: BTreeMap<usize, Vec3>,
    inner: Vec<usize>,
    faces: Vec<[usize; 3]>,
}

/// The patches without layers as the layers move them.
struct Planes {
    /// The vertices on the lines where two of them meet.
    lines: Vec<LineVertex>,
    pieces: Vec<SlipPatch>,
}

impl Planes {
    /// Every vertex that follows a rim: on a line or inside a piece.
    fn points(&self) -> impl Iterator<Item = usize> + '_ {
        (self.lines.iter().map(|l| l.0)).chain(self.pieces.iter().flat_map(|p| p.inner.clone()))
    }

    /// Spread the offsets of the rims, each times its share `scale` of the
    /// layer height, over the lines and the pieces. A point of a piece then
    /// moves by its whole direction.
    fn follow(&self, on_wall: &[bool], scale: &[f64], direction: &mut [Vec3]) {
        let rim: BTreeMap<usize, Vec3> = (self.pieces.iter())
            .flat_map(|p| p.faces.iter().flatten())
            .filter(|&&v| on_wall[v])
            .map(|&v| (v, direction[v]))
            .collect();
        for (&v, &d) in &rim {
            direction[v] = d * scale[v];
        }
        spread_on_lines(&self.lines, direction);
        for piece in &self.pieces {
            spread_in_plane(piece, direction);
        }
        for (&v, &d) in &rim {
            direction[v] = d;
        }
    }

    /// The rim vertices nearest to every vertex that follows a rim, counted
    /// in edges.
    fn nearest_rims(&self, on_wall: &[bool]) -> BTreeMap<usize, Vec<usize>> {
        let mut around = BTreeMap::<usize, BTreeSet<usize>>::new();
        for &t in self.pieces.iter().flat_map(|p| p.faces.iter()) {
            for (a, b) in edges(t) {
                around.entry(a).or_default().insert(b);
                around.entry(b).or_default().insert(a);
            }
        }
        let mut found = BTreeMap::<usize, Vec<usize>>::new();
        let mut ring: BTreeSet<usize> = around.keys().copied().filter(|&v| on_wall[v]).collect();
        for &v in &ring {
            found.insert(v, vec![v]);
        }
        while !ring.is_empty() {
            let mut next = BTreeMap::<usize, BTreeSet<usize>>::new();
            for v in &ring {
                for &u in around[v].iter().filter(|u| !found.contains_key(u)) {
                    next.entry(u).or_default().extend(&found[v]);
                }
            }
            ring = next.keys().copied().collect();
            found.extend(next.into_iter().map(|(v, r)| (v, r.into_iter().collect())));
        }
        found.retain(|&v, _| !on_wall[v]);
        found
    }
}

impl SlipPatch {
    /// The facets that turn over when every vertex goes to `moved`.
    fn folds(&self, original: &[Vec3], moved: impl Fn(usize) -> Vec3) -> Vec<[usize; 3]> {
        (self.faces.iter().copied())
            .filter(|t| {
                let [a, b, c] = t.map(&moved);
                let [p, q, r] = t.map(|v| original[v]);
                (b - a).cross(c - a).dot((q - p).cross(r - p)) <= 0.0
            })
            .collect()
    }

    /// The normal of the piece at vertex `v`.
    fn normal_at(&self, v: usize) -> Vec3 {
        self.normals.get(&v).copied().unwrap_or(self.normal)
    }
}

/// Smallest cosine between the normals of two edge-adjacent facets of a
/// curved piece without layers (about 25 degrees): it may bend, not fold.
const CURVED_SLIP_COS: f64 = 0.9;

/// A vertex on the line where two patches without layers in different
/// planes meet (an opening on a symmetry plane): its direction along that
/// line and its neighbours on the line.
type LineVertex = (usize, Vec3, Vec<usize>);

/// Split the facets of the wall patches without layers into planar pieces
/// (edge-connected facets of one patch), check that each is planar, turn
/// the layer direction of their rim vertices into their plane, and return
/// each piece's normal, its inner vertices and its facets, plus the
/// vertices on the lines where two such patches meet in different planes.
///
/// A rim vertex on several such planes (where a wall, an opening and a
/// symmetry plane meet) moves along all of them: its direction is turned
/// into the line (or point) they share. A vertex on a border between two
/// patches without layers in one plane stays put, so neither patch changes
/// its area; on a border between two planes it slides along their line,
/// spread from the line's ends ([`spread_on_lines`]), so that the half
/// disc of an opening keeps its straight edge on the symmetry plane.
///
/// The facets of a piece that never moves (`still`, see [`still_pieces`]:
/// a solid body beside a fluid) are left out: no layers run into them, so
/// they need no plane and may have any shape.
fn slip_patches(
    surface: &ClosedSurface,
    patches: &[usize],
    port_tol: f64,
    on_wall: &[bool],
    direction: &mut [Vec3],
    slip_rim: &mut [bool],
    still: &[bool],
) -> Result<(Vec<SlipPatch>, Vec<LineVertex>), String> {
    let original = surface.vertices();
    let facets = surface.facets();
    let slip: Vec<usize> = (0..facets.len())
        .filter(|&f| is_slip(patches[f]) && !still.get(f).copied().unwrap_or(false))
        .collect();
    if slip.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let by_face_edge: BTreeMap<Edge, usize> = slip
        .iter()
        .flat_map(|&f| edges(facets[f].triangle.vertices).map(|e| (e, f)))
        .collect();
    // edge-connected components of the slip facets of one patch
    let mut parent: BTreeMap<usize, usize> = slip.iter().map(|&f| (f, f)).collect();
    fn root(parent: &mut BTreeMap<usize, usize>, mut f: usize) -> usize {
        while parent[&f] != f {
            let up = parent[&parent[&f]];
            parent.insert(f, up);
            f = up;
        }
        f
    }
    let mut by_edge = BTreeMap::<Edge, usize>::new();
    // the slip patches on each side of every slip edge
    let mut edge_patches = BTreeMap::<Edge, Vec<usize>>::new();
    for &f in &slip {
        for (a, b) in edges(facets[f].triangle.vertices) {
            edge_patches
                .entry((a.min(b), a.max(b)))
                .or_default()
                .push(f);
            if let Some(g) = by_edge.remove(&(b, a)) {
                // the two sides of a zero-thickness shell meet back to back
                // at its free edges: each side is a plane of its own
                let back_to_back = facets[f].plane.normal().dot(facets[g].plane.normal())
                    < -1.0 + PORT_NORMAL_SLACK;
                // a fold (a rotor interface turning round a corner of its
                // profile) separates two pieces, each planar or gently
                // curved, as two planes of one patch meet at an edge
                let fold = facets[f].plane.normal().dot(facets[g].plane.normal()) < CURVED_SLIP_COS;
                if back_to_back || fold || patches[f] != patches[g] {
                    continue;
                }
                let (x, y) = (root(&mut parent, f), root(&mut parent, g));
                parent.insert(x, y);
            } else {
                by_edge.insert((a, b), f);
            }
        }
    }
    let mut groups = BTreeMap::<usize, Vec<usize>>::new();
    for &f in &slip {
        let r = root(&mut parent, f);
        groups.entry(r).or_default().push(f);
    }
    // the planes of the slip pieces at each vertex, and its slip patches
    let mut planes_at = BTreeMap::<usize, Vec<Vec3>>::new();
    let mut patches_at = BTreeMap::<usize, Vec<usize>>::new();
    let mut result = Vec::new();
    for faces in groups.into_values() {
        let first = &facets[faces[0]];
        let normal = first.plane.normal();
        let origin = original[first.triangle.vertices[0]];
        let name = patch_index(patches[faces[0]]);
        let planar = faces.iter().all(|&f| {
            let facet = &facets[f];
            facet.plane.normal().dot(normal) >= 1.0 - PORT_NORMAL_SLACK
                && facet
                    .triangle
                    .vertices
                    .iter()
                    .all(|&v| (original[v] - origin).dot(normal).abs() <= port_tol)
        });
        // a curved piece: angle-weighted vertex normals; it must not fold
        let mut normals = BTreeMap::<usize, Vec3>::new();
        if !planar {
            let mine: std::collections::BTreeSet<usize> = faces.iter().copied().collect();
            for &f in &faces {
                let t = facets[f].triangle.vertices;
                let n = facets[f].plane.normal();
                for (a, b) in edges(t) {
                    if let Some(&g) = by_face_edge.get(&(b, a))
                        && mine.contains(&g)
                        && facets[g].plane.normal().dot(n) < CURVED_SLIP_COS
                    {
                        return Err(format!(
                            "patch {name} has no layers; a piece of it may bend gently but not fold (an edge turns by more than 25 degrees)"
                        ));
                    }
                }
                for i in 0..3 {
                    let p = original[t[i]];
                    let u = original[t[(i + 1) % 3]] - p;
                    let w = original[t[(i + 2) % 3]] - p;
                    let angle = u.cross(w).length().atan2(u.dot(w));
                    let e = normals.entry(t[i]).or_insert(Vec3::ZERO);
                    *e = *e + n * angle;
                }
            }
            for n in normals.values_mut() {
                *n = *n / n.length();
            }
        }
        let mut inner = Vec::new();
        for &f in &faces {
            let facet = &facets[f];
            for &v in &facet.triangle.vertices {
                let here = normals.get(&v).copied().unwrap_or(normal);
                let list = planes_at.entry(v).or_default();
                if !list.iter().any(|m| m.dot(here) >= 1.0 - PORT_NORMAL_SLACK) {
                    list.push(here);
                }
                let ps = patches_at.entry(v).or_default();
                if !ps.contains(&patches[f]) {
                    ps.push(patches[f]);
                }
                if on_wall[v] {
                    slip_rim[v] = true;
                } else {
                    inner.push(v);
                }
            }
        }
        inner.sort_unstable();
        inner.dedup();
        let triangles = faces.iter().map(|&f| facets[f].triangle.vertices).collect();
        result.push(SlipPatch {
            normal,
            normals,
            inner,
            faces: triangles,
        });
    }
    // rim vertices move in every plane they lie on
    for (&v, planes) in &planes_at {
        if on_wall[v] {
            direction[v] = in_planes(direction[v], planes);
        }
    }
    // Vertices on a border between slip patches: pinned in one plane, on
    // a line between two planes.
    let mut pinned = std::collections::BTreeSet::new();
    let mut line_of = BTreeMap::<usize, Vec3>::new();
    for (&v, ps) in &patches_at {
        if ps.len() < 2 || on_wall[v] {
            continue;
        }
        pinned.insert(v);
        let planes = &planes_at[&v];
        if planes.len() == 2 {
            let l = planes[0].cross(planes[1]);
            if l.length() > 1e-9 {
                line_of.insert(v, l / l.length());
            }
        }
        direction[v] = Vec3::ZERO;
    }
    for piece in &mut result {
        piece.inner.retain(|v| !pinned.contains(v));
    }
    // neighbours of each line vertex along its line: the border edges
    let mut lines = Vec::new();
    for (&v, &l) in &line_of {
        let mut nbrs = Vec::new();
        for (&(a, b), fs) in &edge_patches {
            if a != v && b != v {
                continue;
            }
            let mut ps: Vec<usize> = fs.iter().map(|&f| patches[f]).collect();
            ps.sort_unstable();
            ps.dedup();
            if ps.len() >= 2 {
                nbrs.push(if a == v { b } else { a });
            }
        }
        lines.push((v, l, nbrs));
    }
    Ok((result, lines))
}

/// `d` with its components along `planes`' normals removed (Gram-Schmidt),
/// so it lies in all of the planes.
fn in_planes(d: Vec3, planes: &[Vec3]) -> Vec3 {
    let mut basis = Vec::<Vec3>::new();
    for &n in planes {
        let t = basis.iter().fold(n, |t, &b| t - b * t.dot(b));
        if t.length() > 1e-9 {
            basis.push(t / t.length());
        }
    }
    basis.iter().fold(d, |d, &b| d - b * d.dot(b))
}

/// The layer offset of the vertices on the lines where two patches without
/// layers meet: each moves along its line, by the mean of its neighbours'
/// offsets along it (a harmonic field on the line, by Gauss-Seidel sweeps),
/// so the line's points follow its ends, which move with the walls.
fn spread_on_lines(lines: &[LineVertex], direction: &mut [Vec3]) {
    if lines.is_empty() {
        return;
    }
    let largest = lines
        .iter()
        .flat_map(|(_, _, n)| n.iter())
        .map(|&u| direction[u].length())
        .fold(0.0, f64::max);
    for _ in 0..SPREAD_SWEEPS {
        let mut change = 0.0_f64;
        for (v, l, nbrs) in lines {
            if nbrs.is_empty() {
                continue;
            }
            let mean = nbrs.iter().map(|&u| direction[u].dot(*l)).sum::<f64>() / nbrs.len() as f64;
            let now = direction[*v].dot(*l);
            let next = now + (mean - now) * SPREAD_RELAXATION;
            direction[*v] = *l * next;
            change = change.max((next - now).abs());
        }
        if change <= SPREAD_TOLERANCE * largest.max(f64::MIN_POSITIVE) {
            break;
        }
    }
}

/// Spread the in-plane layer offset of the rim of a patch without layers
/// over its inner vertices (a harmonic field, by over-relaxed Gauss-Seidel
/// sweeps), so its facets give way to the layers as a cap contracts.
fn spread_in_plane(piece: &SlipPatch, direction: &mut [Vec3]) {
    let inner = &piece.inner;
    let mut neighbours = BTreeMap::<usize, Vec<usize>>::new();
    for &t in &piece.faces {
        for (a, b) in edges(t) {
            neighbours.entry(a).or_default().push(b);
            neighbours.entry(b).or_default().push(a);
        }
    }
    for list in neighbours.values_mut() {
        list.sort_unstable();
        list.dedup();
    }
    for &v in inner {
        direction[v] = Vec3::ZERO;
    }
    let largest = neighbours
        .keys()
        .map(|&v| direction[v].length())
        .fold(0.0, f64::max);
    for _ in 0..SPREAD_SWEEPS {
        let mut change = 0.0_f64;
        for &v in inner {
            let list = &neighbours[&v];
            let mean = list.iter().fold(Vec3::ZERO, |s, &u| s + direction[u]) / list.len() as f64;
            let step = (mean - direction[v]) * SPREAD_RELAXATION;
            direction[v] = direction[v] + step;
            change = change.max(step.length());
        }
        if change <= SPREAD_TOLERANCE * largest {
            break;
        }
    }
    for &v in inner {
        let normal = piece.normal_at(v);
        direction[v] = direction[v] - normal * direction[v].dot(normal);
    }
}

const SPREAD_SWEEPS: usize = 20_000;
const SPREAD_RELAXATION: f64 = 1.9;
const SPREAD_TOLERANCE: f64 = 1e-9;

/// Share of the local gap that the layers of one wall may fill.
const GAP_SHARE: f64 = 0.3;
/// Largest change of the layer height per unit length along the wall.
const HEIGHT_RATE: f64 = 0.3;
/// Factor on the height of the vertices of colliding front facets.
/// Along an edge with a cap vertex the height changes by at most this
/// share of the edge's length, over the length of the longer of the two
/// march directions: the similarity of a cap moves its vertices along the
/// cap (by nearly three heights beside a corner of 40°), and two
/// neighbours whose shares differed by more would pass each other.
const CAP_RATE: f64 = 0.5;
/// Sweeps that blend the shares of the rim of a cap over its inside, and
/// the change of share below which they stop.
const CAP_SWEEPS: usize = 200;
const CAP_SETTLED: f64 = 1e-4;
const COLLISION_FACTOR: f64 = 0.7;
const COLLISION_ROUNDS: usize = 60;
/// Layers are not squeezed below this share of their height.
const MIN_SCALE: f64 = 0.02;
/// A gap below this share of the shortest wall edge at a vertex is no gap
/// in front of the vertex: the other wall begins at the vertex itself.
const TIP_GAP: f64 = 0.05;

/// The share of the layer height each wall vertex gets (1: all of it).
///
/// Layers are squeezed where they do not fit, with the same number of
/// layers everywhere (the height scaling of Garimella & Shephard 2000 and
/// Dyedov et al. 2009): first each wall vertex is limited to `GAP_SHARE`
/// of the gap in front of it (the medial-ball thickness of
/// `sizing::thickness`), then the vertices of front facets that still
/// intersect are scaled by `COLLISION_FACTOR` until every front is
/// embedded. The height changes by at most `HEIGHT_RATE` per unit length
/// along the wall.
///
/// The rim of a cap gives way with the wall beside it, unless
/// `fixed_rims`. A cap shrinks about its centre, so a vertex on its rim
/// also slides along the wall, by nearly three heights per height beside
/// a corner of 40°, and the wall vertices beside the rim slide with it
/// (`slide`, see [`fade_cap_shift`]). For these vertices the whole of the
/// way is held to the share of the gap, the height changes along an edge
/// by no more than `CAP_RATE` of its length over that way, and a vertex
/// inside a cap takes no more than the mean of the shares around it: the
/// cap stays similar to itself where its rim keeps the height, and
/// shrinks with the rim where the rim is squeezed. A rim that kept its
/// height beside a wall squeezed to the gap ran into its neighbours at
/// the tip of a wedge of fluid.
///
/// The rim of a patch without layers (a symmetry plane) keeps its height,
/// unless `giving` says [`Rims::CapsAndPlanes`]: then it gives way as a free
/// wall does, also where a facet of the patch would turn over, and the
/// points of the patch follow it (`direction` holds their whole way then).
/// Beside a wall as strongly curved as the layers are thick, a rim that
/// kept its height ran over the facets of its plane.
///
/// At the tip of a sharp wedge of fluid (a plug on its seat, two walls
/// that meet at 45° or less) the other wall begins at the wall vertex
/// itself, and the gap in front of it reads zero. Its layers would get no
/// height and its cells would be flat. Such a vertex marches along the
/// bisector, into the open wedge, so it takes the smallest share of its
/// neighbours along the walls instead ([`TIP_GAP`]).
#[allow(clippy::too_many_arguments)]
fn squeeze(
    surface: &ClosedSurface,
    patches: &[usize],
    triangles: &[[usize; 3]],
    still: &[bool],
    contact: &[[usize; 3]],
    direction: &mut [Vec3],
    planes: &Planes,
    on_wall: &[bool],
    port_vertex: &[bool],
    slip_rim: &[bool],
    slide: &[Vec3],
    steps: &[f64],
    start: Option<&[f64]>,
    giving: Rims,
    keep_first: usize,
) -> Result<Vec<f64>, String> {
    use crate::sizing::surface::SurfaceGeometry;
    use crate::sizing::thickness::OrientedSet;
    let original = surface.vertices();
    let mut scale = start.map_or_else(|| vec![1.0; original.len()], <[f64]>::to_vec);
    let total: f64 = steps.iter().sum();
    if steps.is_empty() {
        return Ok(scale);
    }
    let stack = mesh_layers::Stack::new(steps, keep_first);
    let fixed_rims = giving == Rims::Fixed;
    let planes_give = giving == Rims::CapsAndPlanes;
    let free = |v: usize| on_wall[v] && !port_vertex[v] && (planes_give || !slip_rim[v]);
    // a point of a plane has no share of its own: what is asked of it is
    // asked of the rim
    let rims_of = if planes_give {
        planes.nearest_rims(on_wall)
    } else {
        BTreeMap::new()
    };
    for (&v, rim) in &rims_of {
        for &u in rim {
            scale[u] = scale[u].min(scale[v]);
        }
        scale[v] = 1.0;
    }
    // a vertex of a cap, on its rim or inside, that gives way with the wall
    let cap = |v: usize| port_vertex[v] && !slip_rim[v] && !fixed_rims;
    // a vertex that slides along the wall with a cap: on its rim, inside
    // it, or on the wall beside it
    let slides = |v: usize| cap(v) || (!fixed_rims && slide[v] != Vec3::ZERO);
    // Such a vertex travels farther than the layers are high (nearly three
    // heights per height beside a corner of 40°): the whole of its way is
    // held to the gap, and gaps that much wider are looked for.
    let way = |v: usize| {
        if slides(v) {
            direction[v].length().max(1.0)
        } else {
            1.0
        }
    };
    let geometry = SurfaceGeometry::new(surface);
    // gaps are measured to the walls that bound the layers: a piece that
    // never moves (a solid behind a contact) lies on the wall itself
    let set = if still.is_empty() {
        OrientedSet::new(&geometry)
    } else {
        let moving: Vec<[usize; 3]> = triangles
            .iter()
            .zip(still)
            .filter(|(_, s)| !**s)
            .map(|(t, _)| *t)
            .collect();
        OrientedSet::new(&SurfaceGeometry::from_triangles(original.to_vec(), moving))
    };
    let env = |name: &str| std::env::var(name).ok().and_then(|v| v.parse::<f64>().ok());
    let wedge = env("KOFL_X_WEDGE_DEG").unwrap_or(45.0).to_radians();
    let core_cells = env("KOFL_X_CORE_CELLS");
    let rate_x = env("KOFL_X_RATE").unwrap_or(HEIGHT_RATE);
    let reach = 1.01 * total / GAP_SHARE * if core_cells.is_some() { 3.0 } else { 1.0 };
    // the neighbours along the wall, and those over every facet
    let mut neighbours = vec![Vec::new(); original.len()];
    let mut around = vec![Vec::new(); original.len()];
    for (f, t) in triangles.iter().enumerate() {
        for (a, b) in edges(*t) {
            around[a].push(b);
            around[b].push(a);
            if is_wall(patches[f]) {
                neighbours[a].push(b);
                neighbours[b].push(a);
            }
        }
    }
    // the smallest gap in front of each wall vertex
    let mut gap = vec![f64::INFINITY; original.len()];
    for (f, t) in triangles.iter().enumerate() {
        if !is_wall(patches[f]) {
            continue;
        }
        let n = geometry.normals[f];
        for &v in t {
            if !free(v) && !(on_wall[v] && cap(v)) {
                continue;
            }
            if let Some(g) = set.thickness(original[v], n, n * -1.0, wedge, reach * way(v)) {
                gap[v] = gap[v].min(g);
            }
        }
    }
    // a vertex at the tip of a wedge: the other wall begins at it
    let tip: Vec<bool> = (0..original.len())
        .map(|v| {
            let shortest = (neighbours[v].iter())
                .map(|&u| (original[u] - original[v]).length())
                .fold(f64::INFINITY, f64::min);
            gap[v] < TIP_GAP * shortest
        })
        .collect();
    for v in 0..original.len() {
        if gap[v].is_finite() && !tip[v] {
            let room = match core_cells {
                // half the gap less half of the cells kept in its middle,
                // a cell as wide as the wall edges at the vertex are long
                Some(m) => {
                    let n = neighbours[v].len().max(1) as f64;
                    let h = neighbours[v]
                        .iter()
                        .map(|&u| (original[u] - original[v]).length())
                        .sum::<f64>()
                        / n;
                    (0.5 * gap[v] - 0.5 * m * h).max(MIN_SCALE * total)
                }
                None => GAP_SHARE * gap[v],
            };
            scale[v] = scale[v].min(room / (total * way(v)));
        }
    }
    let beside: Vec<f64> = (0..original.len())
        .map(|v| {
            (neighbours[v].iter())
                .filter(|&&u| !tip[u])
                .map(|&u| scale[u])
                .fold(f64::INFINITY, f64::min)
        })
        .collect();
    for v in 0..original.len() {
        if !tip[v] {
            continue;
        }
        scale[v] = scale[v].min(if beside[v].is_finite() {
            beside[v].max(MIN_SCALE)
        } else {
            // walls that nearly touch over a whole patch: a gap after all
            GAP_SHARE * gap[v] / total
        });
    }
    // the vertices inside the caps that give way
    let inside: Vec<usize> = (0..original.len())
        .filter(|&v| cap(v) && !on_wall[v])
        .collect();
    // the way of every vertex over its height, before a plane follows its rim
    let length: Vec<f64> = direction.iter().map(|d| d.length()).collect();
    let limit = |scale: &mut Vec<f64>| {
        // A point inside a cap takes no more than the mean of the shares
        // around it: where its rim is squeezed the cap shrinks with the
        // rim, and where the rim keeps its height the cap stays similar
        // to itself. Each sweep only lowers, so stopping early is safe.
        if (0..original.len()).any(|v| cap(v) && scale[v] < 1.0) {
            for _ in 0..CAP_SWEEPS {
                let mut step = 0.0_f64;
                for &v in &inside {
                    let sum: f64 = around[v].iter().map(|&u| scale[u]).sum();
                    let mean = sum / around[v].len().max(1) as f64;
                    if mean < scale[v] {
                        step = step.max(scale[v] - mean);
                        scale[v] = mean;
                    }
                }
                if step < CAP_SETTLED {
                    break;
                }
            }
        }
        let mut queue: std::collections::VecDeque<usize> =
            (0..original.len()).filter(|&v| scale[v] < 1.0).collect();
        while let Some(v) = queue.pop_front() {
            for &u in &around[v] {
                if !free(u) && !cap(u) {
                    continue;
                }
                // two vertices of a cap move along it by their shares of
                // the similarity: their shares differ by less than would
                // let one pass the other
                let rate = if slides(u) || slides(v) {
                    let longest = length[u].max(length[v]);
                    rate_x.min(CAP_RATE / longest.max(1.0))
                } else {
                    rate_x
                };
                let bound = scale[v] + rate * (original[u] - original[v]).length() / total;
                if scale[u] > bound {
                    scale[u] = bound;
                    queue.push_back(u);
                }
            }
        }
    };
    limit(&mut scale);
    let extent = surface.bounds().extent().max_abs_component();
    let mut rounds = 0;
    loop {
        // every front must be embedded; fix the outermost first
        let mut hit = Vec::new();
        if planes_give {
            planes.follow(on_wall, &scale, direction);
        }
        let mut folds = Vec::new();
        for level in (0..steps.len()).rev() {
            let displaced: Vec<_> = (0..original.len())
                .map(|i| original[i] + direction[i] * stack.distance(level + 1, scale[i]))
                .collect();
            hit = super::intersection::collisions(&displaced, contact, extent, usize::MAX);
            if planes_give {
                folds = (planes.pieces.iter())
                    .flat_map(|p| p.folds(original, |v| displaced[v]))
                    .collect();
            }
            if !hit.is_empty() || !folds.is_empty() {
                break;
            }
        }
        if hit.is_empty() && folds.is_empty() {
            break;
        }
        rounds += 1;
        let mut touched = vec![false; original.len()];
        let hit = hit.into_iter().flat_map(|(i, j)| [contact[i], contact[j]]);
        for v in hit.chain(folds).flatten() {
            touched[v] = true;
            for &u in rims_of.get(&v).into_iter().flatten() {
                touched[u] = true;
            }
        }
        let mut changed = false;
        for v in 0..original.len() {
            if touched[v] && free(v) && scale[v] * COLLISION_FACTOR >= MIN_SCALE {
                scale[v] *= COLLISION_FACTOR;
                changed = true;
            }
        }
        if !changed || rounds > COLLISION_ROUNDS {
            // the caller's embedding check reports the place
            break;
        }
        limit(&mut scale);
    }
    if crate::trace_enabled() {
        let squeezed = (0..original.len())
            .filter(|&v| free(v) && scale[v] < 1.0)
            .count();
        let least = scale.iter().copied().fold(1.0, f64::min);
        eprintln!(
            "kofl trace: layers squeezed at {squeezed} of {} wall vertices, least share {least:.3}, {rounds} collision rounds",
            on_wall.iter().filter(|&&w| w).count()
        );
    }
    Ok(scale)
}

/// The vertices of a single oriented edge loop (a port rim), in order.
fn loop_vertices(edges: &[Edge]) -> Result<Vec<usize>, String> {
    let next: BTreeMap<_, _> = edges.iter().copied().collect();
    if edges.len() < 3 || next.len() != edges.len() {
        return Err("branched or empty rim loop".into());
    }
    let mut ids = Vec::new();
    let mut seen = BTreeSet::new();
    let mut at = edges[0].0;
    while seen.insert(at) {
        ids.push(at);
        at = *next.get(&at).ok_or("open rim loop")?;
    }
    if at != ids[0] || ids.len() != edges.len() {
        return Err("a rim must be one simple loop".into());
    }
    Ok(ids)
}

/// Layer direction at a wall vertex where more wall sectors meet than an
/// exact miter can serve: the least-squares direction with unit advance
/// along every sector normal, pulled lightly to the mean normal. `None`
/// when a sector would see less than `MIN_ADVANCE` of the step.
fn best_direction(groups: &[Vec3]) -> Option<Vec3> {
    const MIN_ADVANCE: f64 = 0.35;
    const PULL: f64 = 1e-3;
    let normals: Vec<Vec3> = groups.iter().map(|g| *g / g.length()).collect();
    let mean = normals.iter().fold(Vec3::ZERO, |a, &n| a + n);
    if mean.length() < 1e-9 {
        return None;
    }
    let mean = mean / mean.length();
    let mut m = [[0.0f64; 3]; 3];
    let mut rhs = [PULL * mean.x, PULL * mean.y, PULL * mean.z];
    for n in &normals {
        let c = [n.x, n.y, n.z];
        for (r, row) in m.iter_mut().enumerate() {
            for (k, value) in row.iter_mut().enumerate() {
                *value += c[r] * c[k];
            }
            rhs[r] += c[r];
        }
    }
    for (r, row) in m.iter_mut().enumerate() {
        row[r] += PULL;
    }
    let det = |a: &[[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let d = det(&m);
    if d.abs() < 1e-300 {
        return None;
    }
    let mut x = [0.0f64; 3];
    for (k, value) in x.iter_mut().enumerate() {
        let mut a = m;
        for r in 0..3 {
            a[r][k] = rhs[r];
        }
        *value = det(&a) / d;
    }
    let direction = Vec3::new(x[0], x[1], x[2]);
    let visible = normals.iter().all(|n| direction.dot(*n) >= MIN_ADVANCE);
    (direction.length().is_finite() && visible).then_some(direction)
}

/// Least advance along a facet normal below which a wall vertex's layer
/// direction is replaced by [`most_normal`].
const POOR_ADVANCE: f64 = 0.3;
/// A miter direction longer than this (times the layer height) is
/// compared with [`most_normal`].
const LONG_MITER: f64 = 3.0;

/// The unit direction with the largest least advance along the given unit
/// normals (the centre of their smallest enclosing cone), found by walking
/// toward the worst-served normal with a shrinking step, and that advance.
fn most_normal(normals: &[Vec3]) -> (Vec3, f64) {
    let least = |d: Vec3| {
        normals
            .iter()
            .map(|n| d.dot(*n))
            .fold(f64::INFINITY, f64::min)
    };
    let sum = normals.iter().fold(Vec3::ZERO, |a, &n| a + n);
    let mut d = if sum.length() > 1e-12 {
        sum / sum.length()
    } else {
        normals.first().copied().unwrap_or(Vec3::ZERO)
    };
    let mut best = (d, least(d));
    let mut step = 0.5;
    for _ in 0..200 {
        let mut worst = d;
        let mut advance = f64::INFINITY;
        for n in normals {
            if d.dot(*n) < advance {
                advance = d.dot(*n);
                worst = *n;
            }
        }
        let next = d + worst * step;
        if next.length() < 1e-12 {
            break;
        }
        d = next / next.length();
        let a = least(d);
        if a > best.1 {
            best = (d, a);
        }
        step *= 0.97;
    }
    best
}

#[cfg(test)]
mod direction_tests {
    use super::*;

    fn unit(x: f64, y: f64, z: f64) -> Vec3 {
        let v = Vec3::new(x, y, z);
        v / v.length()
    }

    // Keep rule (FE-03, wall layers over relaxed lines): where four wall
    // sectors meet (the tip of a shallow four-sided pyramid) no exact
    // miter exists, and the layer direction is the one all four see alike:
    // the axis, with the same advance along each. A sector the direction
    // would leave behind (a wall folded back) is refused, not averaged in.
    #[test]
    fn four_sectors_share_the_best_direction_or_are_refused() {
        let tip = [
            unit(0.5, 0.0, 1.0),
            unit(-0.5, 0.0, 1.0),
            unit(0.0, 0.5, 1.0),
            unit(0.0, -0.5, 1.0),
        ];
        let d = best_direction(&tip).unwrap();
        assert!(d.x.abs() < 1e-6 && d.y.abs() < 1e-6 && d.z > 1.0);
        for n in &tip {
            assert!((d.dot(*n) - 1.0).abs() < 1e-2);
        }
        let folded = [
            unit(1.0, 0.0, 0.2),
            unit(-1.0, 0.0, 0.2),
            unit(0.0, 1.0, 0.2),
            unit(0.0, 0.0, -1.0),
        ];
        assert!(best_direction(&folded).is_none());
    }

    // Keep rule: the fallback direction of a wall vertex is the centre of
    // the smallest cone around its facet normals. For three normals 60
    // degrees off an axis plus one heavy cluster near one of them, the
    // mean leans to the cluster; the most normal direction stays on the
    // axis with advance cos 60 for all.
    #[test]
    fn most_normal_is_the_centre_of_the_cone_not_the_mean() {
        let ring = |k: f64| {
            let a = std::f64::consts::TAU * k / 3.0;
            let s = 60f64.to_radians().sin();
            Vec3::new(s * a.cos(), s * a.sin(), 0.5)
        };
        let mut normals = vec![ring(0.0), ring(1.0), ring(2.0)];
        for _ in 0..20 {
            normals.push(ring(0.0));
        }
        let (d, advance) = most_normal(&normals);
        assert!((advance - 0.5).abs() < 2e-3, "{advance}");
        assert!(d.z > 0.999, "{d:?}");
    }

    // Keep rule: where a sliver runs out on a kept line, three wall
    // sectors nearly lie in a fan (the third normal 2 degrees out of the
    // plane of the other two). The exact miter that offsets all three is
    // then more than LONG_MITER long and travels sideways (the layer
    // fronts collided there on the maintainer's case); the centre of the
    // cone advances at least as far on every sector with a length near
    // 1 / cos 25. Breaks when `most_normal` follows the miter.
    #[test]
    fn a_fan_of_three_sectors_has_a_long_miter_and_a_short_cone_centre() {
        let (a, o) = (50f64.to_radians(), 2f64.to_radians());
        let m = 25f64.to_radians();
        let normals = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(a.sin(), 0.0, a.cos()),
            Vec3::new(m.sin() * o.cos(), o.sin(), m.cos() * o.cos()),
        ];
        // the miter d with d . n = 1 for all three (Cramer)
        let det = normals[0].dot(normals[1].cross(normals[2]));
        let miter = (normals[1].cross(normals[2])
            + normals[2].cross(normals[0])
            + normals[0].cross(normals[1]))
            / det;
        for n in normals {
            assert!((miter.dot(n) - 1.0).abs() < 1e-9);
        }
        assert!(miter.length() > LONG_MITER, "{}", miter.length());
        let (d, advance) = most_normal(&normals);
        assert!((d.length() - 1.0).abs() < 1e-9);
        assert!(advance > 0.9 * m.cos(), "{advance}");
        assert!(advance * miter.length() > 2.0);
    }
}

#[cfg(test)]
mod still_tests {
    use super::*;
    use mesh_core::geometry::PatchId;
    use mesh_geometry::SurfaceTriangle;

    // Keep rule (MD-13, M5b step 3): a wall without layers must be flat
    // or bend gently in each piece, because layers run into it and its
    // points slide in it. A piece that never moves (a solid body beside a
    // fluid: no layered facet, no point copies) takes no layers and may
    // have any shape: a prism whose side wall bends by 20 degrees or less
    // from edge to edge and folds by 80 at one edge (a drop: an arc and
    // its two tangents) is refused as a moving wall and left out as a
    // still one. Breaks when the still pieces go through the
    // fold check again (the outside of a coarse tube or housing of an
    // assembly then stops the build). The assembly tests have boxes only,
    // whose faces are flat.
    #[test]
    fn a_piece_that_never_moves_may_fold() {
        // the tip of the drop, then its arc from 40 to 320 degrees
        let tip = Vec3::new(1.0 / 40f64.to_radians().cos(), 0.0, 0.0);
        let ring: Vec<Vec3> = std::iter::once(tip)
            .chain((2..=16).map(|k| {
                let a = std::f64::consts::TAU * k as f64 / 18.0;
                Vec3::new(a.cos(), a.sin(), 0.0)
            }))
            .collect();
        let n = ring.len();
        let mut points = ring.clone();
        points.extend(ring.iter().map(|&p| p + Vec3::new(0.0, 0.0, 1.0)));
        let mut triangles: Vec<[usize; 3]> = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            triangles.push([i, j, j + n]);
            triangles.push([i, j + n, i + n]);
        }
        for k in 1..n - 1 {
            triangles.push([0, k + 1, k]);
            triangles.push([n, n + k, n + k + 1]);
        }
        let tag = WALL + SLIP;
        let patches = vec![tag; triangles.len()];
        let surface = ClosedSurface::new(
            points.clone(),
            triangles
                .iter()
                .map(|&vertices| SurfaceTriangle {
                    vertices,
                    patch: PatchId(0),
                })
                .collect(),
            vec!["solid".to_string()],
        )
        .unwrap();
        let on_wall = vec![false; points.len()];
        let run = |still: &[bool]| {
            let mut direction = vec![Vec3::ZERO; points.len()];
            let mut rim = vec![false; points.len()];
            slip_patches(
                &surface,
                &patches,
                1e-9,
                &on_wall,
                &mut direction,
                &mut rim,
                still,
            )
        };
        let refused = run(&[]).err().unwrap_or_default();
        assert!(refused.contains("but not fold"), "{refused}");
        let still = still_pieces(&triangles, &[], &patches, &[tag]);
        assert!(still.len() == triangles.len() && still.iter().all(|&s| s));
        let (pieces, lines) = run(&still).unwrap();
        assert!(pieces.is_empty() && lines.is_empty());
    }
}
