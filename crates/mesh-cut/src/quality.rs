//! Wall faces that lie behind the centre of their cell.

use crate::geometry::{Geometry, add, dot, norm, scale, sub};
use crate::mesh::Mesh;
use rayon::prelude::*;

/// The largest angle, in degrees, between two boundary faces of one cell
/// that share an edge and are still pieces of one face of a smooth wall.
/// The pieces of a wall face over a curved wall differ by a few degrees; at
/// an edge of the wall the two sides of a cell stand apart by far more.
pub const SMOOTH_WALL_DEG: f64 = 30.0;

/// The faces of `run` that lie behind the centre of `cell`: faces of the
/// cell in one wall, inside the mesh for now, which later become a boundary
/// of it (the interface of two regions). The
/// pieces of a bent face count with the distance of the joined face.
pub(crate) fn behind_centre(mesh: &Mesh, geo: &Geometry, cell: usize, run: &[usize]) -> Vec<usize> {
    let xc = geo.cell_centroid[cell];
    // (out of the cell)
    let area = |f: usize| {
        let s = geo.face_area[f];
        if mesh.owner[f] as usize == cell {
            s
        } else {
            scale(s, -1.0)
        }
    };
    let ahead = |s: [f64; 3], x: [f64; 3]| dot(s, sub(x, xc)) > 0.0;
    let mut bad: Vec<bool> = run
        .iter()
        .map(|&f| !ahead(area(f), geo.face_centroid[f]))
        .collect();
    if run.len() > 1 && bad.contains(&true) {
        let unit = |f: usize| scale(area(f), 1.0 / norm(area(f)));
        let smooth = SMOOTH_WALL_DEG.to_radians().cos();
        for set in smooth_sets_of(mesh, &unit, run, smooth) {
            let (mut s, mut x, mut sum) = ([0.0; 3], [0.0; 3], 0.0);
            for &i in &set {
                let w = norm(area(run[i]));
                s = add(s, area(run[i]));
                x = add(x, scale(geo.face_centroid[run[i]], w));
                sum += w;
            }
            if sum > 0.0 && ahead(s, scale(x, 1.0 / sum)) {
                set.iter().for_each(|&i| bad[i] = false);
            }
        }
    }
    run.iter()
        .zip(bad)
        .filter_map(|(&f, b)| b.then_some(f))
        .collect()
}

/// The walls between a fluid and a solid cell that lie behind the centre of
/// one of the two, ascending: each region takes its own distance to their
/// interface, and both must be positive.
pub(crate) fn behind_centres(
    m: &Mesh,
    geo: &Geometry,
    inside: &(dyn Fn(usize) -> bool + Sync),
) -> Vec<usize> {
    let mut wall: Vec<(usize, u32, usize)> = (0..m.n_interior_faces())
        .into_par_iter()
        .filter_map(|f| {
            let (o, n) = (m.owner[f] as usize, m.neighbour[f] as usize);
            (inside(o) != inside(n)).then(|| [(o, m.cell_zone[n], f), (n, m.cell_zone[o], f)])
        })
        .flatten_iter()
        .collect();
    wall.sort_unstable();
    // (the faces of one cell to one region)
    let mut bad: Vec<usize> = wall
        .chunk_by(|a, b| (a.0, a.1) == (b.0, b.1))
        .flat_map(|run| {
            let faces: Vec<usize> = run.iter().map(|r| r.2).collect();
            behind_centre(m, geo, run[0].0, &faces)
        })
        .collect();
    bad.sort_unstable();
    bad.dedup();
    bad
}

/// The faces `run` of one cell as the sets of two or more that hang together
/// over shared edges across which the normals `unit` (all out of the cell)
/// differ by no more than the angle whose cosine is `smooth`; the members of
/// a set are positions in `run`, ascending.
fn smooth_sets_of(
    mesh: &Mesh,
    unit: &dyn Fn(usize) -> [f64; 3],
    run: &[usize],
    smooth: f64,
) -> Vec<Vec<usize>> {
    let mut set: Vec<usize> = (0..run.len()).collect();
    let root = |set: &[usize], mut i: usize| {
        while set[i] != i {
            i = set[i];
        }
        i
    };
    let mut edge: std::collections::HashMap<(u32, u32), usize> = std::collections::HashMap::new();
    for (i, &f) in run.iter().enumerate() {
        let nodes = mesh.face(f);
        for k in 0..nodes.len() {
            let (u, v) = (nodes[k], nodes[(k + 1) % nodes.len()]);
            let Some(&j) = edge.get(&(u.min(v), u.max(v))) else {
                edge.insert((u.min(v), u.max(v)), i);
                continue;
            };
            let (a, b) = (root(&set, i), root(&set, j));
            // a piece without area has no normal: the test fails for NaN
            if a != b && dot(unit(f), unit(run[j])) >= smooth {
                set[a.max(b)] = a.min(b);
            }
        }
    }
    let mut out: std::collections::BTreeMap<usize, Vec<usize>> = std::collections::BTreeMap::new();
    for i in 0..run.len() {
        out.entry(root(&set, i)).or_default().push(i);
    }
    out.into_values().filter(|s| s.len() > 1).collect()
}
