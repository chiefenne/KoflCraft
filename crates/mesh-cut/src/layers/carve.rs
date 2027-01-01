//! Solid cells taken apart: in two at an inner edge of the body, or into
//! pyramids.

use super::cleave::{Halves, bisector, halves};
use crate::Mesh;
use crate::cut::{Face, Parents, build_ordered, face_ok};
use crate::geometry::{Geometry, dot, norm, scale, sub};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};

type P3 = [f64; 3];

/// A solid cell is cut in two at an inner edge of the body where the cosine
/// between a wall face and the line to it from the centroid is below this.
const WRAPPED: f64 = 0.35;

/// Steps to the point of a cell farthest below all its faces.
const STEPS: usize = 300;

/// A cell is taken apart from a point at least this part of its size below
/// all its faces.
const BELOW: f64 = 0.01;

/// Cuts the cells whose centroid lies beside one of their faces on `wall` in
/// two, along the edge between two of these faces. No point is put into a
/// face or an edge of the wall, which the layers share. Cells next to one
/// that was cut wait for the next pass; `false` if none was cut.
pub(super) fn unwrap(
    from: &Parents<'_>,
    points: &mut Vec<P3>,
    faces: &mut Vec<Face>,
    cells: &mut Vec<u32>,
    names: &[String],
    wall: usize,
) -> Result<bool, String> {
    let (mesh, order) = build_ordered(from, points, faces, cells, names)?;
    let geo = Geometry::compute(&mesh);
    let on_wall = mesh.boundaries[wall].range();
    let shore: HashSet<(u32, u32)> = on_wall
        .clone()
        .flat_map(|f| {
            let r = mesh.face(f);
            (0..r.len()).map(|i| edge(r[i], r[(i + 1) % r.len()]))
        })
        .collect();
    // (the faces of a boundary follow each other by their cell)
    let owner = &mesh.owner[on_wall.clone()];
    let mut cuts: Vec<Halves> = owner
        .par_chunk_by(|a, b| a == b)
        .filter(|v| v.len() > 1)
        .filter_map(|v| {
            let c = v[0] as usize;
            let tops: Vec<usize> = mesh
                .cell_face_iter(c)
                .map(|f| f.0)
                .filter(|f| on_wall.contains(f))
                .collect();
            let cos = |f: usize| {
                let (s, d) = (
                    geo.face_area[f],
                    sub(geo.face_centroid[f], geo.cell_centroid[c]),
                );
                dot(d, s) / (norm(d) * norm(s)).max(f64::MIN_POSITIVE)
            };
            let now = tops.iter().map(|&f| cos(f)).fold(1.0, f64::min);
            if now >= WRAPPED {
                return None;
            }
            let mut best: Option<Halves> = None;
            for (i, &f) in tops.iter().enumerate() {
                for &g in &tops[i + 1..] {
                    let Some((u, v)) = common(&mesh, f, g) else {
                        continue;
                    };
                    let Some(plane) = bisector(u, v, geo.face_area[f], geo.face_area[g]) else {
                        continue;
                    };
                    let Some(h) = halves(&mesh, c, &plane, &|f| on_wall.contains(&f), true) else {
                        continue;
                    };
                    let whole = h.new.iter().all(|e| !shore.contains(&e.0))
                        && h.part[0].iter().all(|p| {
                            !on_wall.contains(&(p.0 as usize))
                                || h.part[1].iter().all(|q| q.0 != p.0)
                        });
                    if whole
                        && h.quality > now + 0.1
                        && best.as_ref().is_none_or(|b| h.quality > b.quality)
                    {
                        best = Some(h);
                    }
                }
            }
            best
        })
        .collect();
    cuts.sort_by(|a, b| b.quality.total_cmp(&a.quality));
    let np = mesh.points.len() as u32;
    let mut busy: HashSet<u32> = HashSet::new();
    let mut inserted: HashMap<(u32, u32), u32> = HashMap::new();
    let mut fresh = vec![false; faces.len()];
    let any = !cuts.is_empty();
    for h in cuts {
        let near: Vec<u32> = mesh
            .cell_face_iter(h.cell)
            .filter(|&(f, _)| f < mesh.n_interior_faces())
            .map(|(f, nb)| if nb { mesh.owner[f] } else { mesh.neighbour[f] })
            .chain([h.cell as u32])
            .collect();
        if near.iter().any(|c| busy.contains(c))
            || h.new.iter().any(|e| inserted.contains_key(&e.0))
        {
            continue;
        }
        busy.extend(near);
        let id: Vec<u32> = h
            .new
            .iter()
            .map(|&(e, x)| {
                points.push(x);
                let i = (points.len() - 1) as u32;
                inserted.insert(e, i);
                i
            })
            .collect();
        let at = |r: &[u32]| -> Vec<u32> {
            r.iter()
                .map(|&i| if i < np { i } else { id[(i - np) as usize] })
                .collect()
        };
        let old = h.cell as u32;
        let second = cells.len() as u32;
        cells.push(cells[h.cell]);
        let [one, two] = h.part;
        let cut: HashSet<u32> = one.iter().map(|p| p.0).collect();
        // (the rings of the parts are turned out of the cell)
        for (f, r) in one {
            let k = order[f as usize] as usize;
            let b = faces[k].b;
            let b = if b == i64::from(old) {
                i64::from(faces[k].a)
            } else {
                b
            };
            faces[k] = Face {
                ring: at(&r),
                a: old,
                b,
            };
            fresh[k] = true;
        }
        for (f, r) in two {
            let k = order[f as usize] as usize;
            let b = if faces[k].b == i64::from(old) {
                i64::from(faces[k].a)
            } else {
                faces[k].b
            };
            let part = Face {
                ring: at(&r),
                a: second,
                b,
            };
            if cut.contains(&f) {
                faces.push(part);
                fresh.push(true);
            } else {
                faces[k] = part;
                fresh[k] = true;
            }
        }
        faces.push(Face {
            ring: at(&h.section),
            a: old,
            b: i64::from(second),
        });
        fresh.push(true);
    }
    // the new points in the edges of the faces round about
    let mut marked = vec![false; np as usize];
    for e in inserted.keys() {
        marked[e.0 as usize] = true;
        marked[e.1 as usize] = true;
    }
    for (f, _) in faces.iter_mut().zip(&fresh).filter(|(_, new)| !**new) {
        let r = &f.ring;
        if r.iter().filter(|&&i| marked[i as usize]).count() < 2 {
            continue;
        }
        let mut ring = Vec::with_capacity(r.len() + 1);
        for i in 0..r.len() {
            let (u, v) = (r[i], r[(i + 1) % r.len()]);
            ring.push(u);
            if let Some(&x) = inserted.get(&edge(u, v)) {
                ring.push(x);
            }
        }
        f.ring = ring;
    }
    Ok(any)
}

/// The ends of the line two faces share.
fn common(mesh: &Mesh, f: usize, g: usize) -> Option<(P3, P3)> {
    let (r, q) = (mesh.face(f), mesh.face(g));
    let both: Vec<P3> = (0..r.len())
        .flat_map(|i| {
            let (u, v) = (r[i], r[(i + 1) % r.len()]);
            let shared = (0..q.len()).any(|j| q[j] == v && q[(j + 1) % q.len()] == u);
            [u, v].into_iter().filter(move |_| shared)
        })
        .map(|i| mesh.points[i as usize])
        .collect();
    let first = *both.first()?;
    let far = |x: P3| {
        both.iter().copied().fold(x, |a, b| {
            if norm(sub(b, x)) > norm(sub(a, x)) {
                b
            } else {
                a
            }
        })
    };
    let u = far(first);
    Some((u, far(u)))
}

/// Which cells have a face that the discretisation refuses.
pub(super) fn refused(
    from: &Parents<'_>,
    points: &[P3],
    faces: &[Face],
    cells: &[u32],
    names: &[String],
) -> Result<Vec<bool>, String> {
    let (mesh, _) = build_ordered(from, points, faces, cells, names)?;
    let geo = Geometry::compute(&mesh);
    let mut bad = vec![false; mesh.n_cells];
    for f in 0..mesh.n_faces() {
        if !face_ok(&mesh, &geo, f) {
            bad[mesh.owner[f] as usize] = true;
            if f < mesh.n_interior_faces() {
                bad[mesh.neighbour[f] as usize] = true;
            }
        }
    }
    Ok(bad)
}

/// Takes the `chosen` cells apart into pyramids, one on every face, with
/// their tops at a point from which all faces are seen from below: the
/// centroid of a pyramid lies below its face. Such pyramids are no longer
/// `whole`: they are not merged for their size. `false` if there was no cell
/// with such a point.
pub(super) fn star(
    from: &Parents<'_>,
    points: &mut Vec<P3>,
    faces: &mut Vec<Face>,
    cells: &mut Vec<u32>,
    whole: &mut Vec<bool>,
    names: &[String],
    chosen: &[bool],
) -> Result<bool, String> {
    let (mesh, order) = build_ordered(from, points, faces, cells, names)?;
    let geo = Geometry::compute(&mesh);
    let mut any = false;
    for c in (0..mesh.n_cells).filter(|&c| chosen[c]) {
        let sides: Vec<(usize, P3, P3)> = mesh
            .cell_face_iter(c)
            .map(|(f, nb)| {
                let s = scale(geo.face_area[f], if nb { -1.0 } else { 1.0 });
                (f, s, geo.face_centroid[f])
            })
            .collect();
        let size = sides.iter().map(|s| norm(s.1)).sum::<f64>().sqrt();
        let Some(x) = below(geo.cell_centroid[c], &sides, size) else {
            continue;
        };
        // the faces at every edge, by the way they pass it (a cell pinched at
        // an edge has two each way)
        let mut edges: BTreeMap<(u32, u32), [Vec<usize>; 2]> = BTreeMap::new();
        for (k, (f, nb)) in mesh.cell_face_iter(c).enumerate() {
            let r = mesh.face(f);
            for i in 0..r.len() {
                let (u, v) = (r[i], r[(i + 1) % r.len()]);
                edges.entry(edge(u, v)).or_default()[usize::from((u < v) == nb)].push(k);
            }
        }
        if edges.values().any(|[a, b]| a.len() != b.len()) {
            continue;
        }
        any = true;
        let top = points.len() as u32;
        points.push(x);
        let first = cells.len() as u32;
        let number = |k: usize| {
            if k == 0 {
                c as u32
            } else {
                first + k as u32 - 1
            }
        };
        whole[c] = false;
        for _ in 1..sides.len() {
            cells.push(cells[c]);
            whole.push(false);
        }
        for (k, s) in sides.iter().enumerate() {
            let f = &mut faces[order[s.0] as usize];
            if f.a == c as u32 {
                f.a = number(k);
            } else {
                f.b = i64::from(number(k));
            }
        }
        for ((u, v), [up, down]) in edges {
            for (&k, &l) in up.iter().zip(&down).filter(|(k, l)| k != l) {
                // (the face on `k` goes from u to v, that of its pyramid
                // at this edge the other way)
                faces.push(Face {
                    ring: vec![v, u, top],
                    a: number(k),
                    b: i64::from(number(l)),
                });
            }
        }
    }
    Ok(any)
}

/// The point farthest below all `sides` (area vector out of the cell,
/// centroid), from `x` in steps away from the nearest one.
fn below(x: P3, sides: &[(usize, P3, P3)], size: f64) -> Option<P3> {
    let planes: Vec<(P3, P3)> = sides
        .iter()
        .filter(|s| norm(s.1) > 1e-6 * size * size)
        .map(|s| (scale(s.1, 1.0 / norm(s.1)), s.2))
        .collect();
    let nearest = |x: P3| {
        planes.iter().map(|&(n, p)| (dot(sub(p, x), n), n)).fold(
            (f64::INFINITY, [0.0; 3]),
            |a, b| if b.0 < a.0 { b } else { a },
        )
    };
    let (mut at, mut step) = (x, 0.1 * size);
    let mut best = (nearest(x).0, x);
    for _ in 0..STEPS {
        at = sub(at, scale(nearest(at).1, step));
        step *= 0.98;
        let d = nearest(at).0;
        if d > best.0 {
            best = (d, at);
        }
    }
    (best.0 > BELOW * size).then_some(best.1)
}

fn edge(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One cell with an L for its base, the wall on the two sides at the
    /// inner corner.
    struct Ell {
        points: Vec<P3>,
        faces: Vec<Face>,
        cells: Vec<u32>,
        names: [String; 2],
    }

    impl Ell {
        fn new() -> Self {
            let base = [
                [0.0, 0.0],
                [2.0, 0.0],
                [2.0, 1.0],
                [1.0, 1.0],
                [1.0, 2.0],
                [0.0, 2.0],
            ];
            let points = [0.0, 1.0]
                .iter()
                .flat_map(|&z| base.map(|p| [p[0], p[1], z]))
                .collect();
            let mut faces = vec![
                Face {
                    ring: (0..6).rev().collect(),
                    a: 0,
                    b: -1,
                },
                Face {
                    ring: (6..12).collect(),
                    a: 0,
                    b: -1,
                },
            ];
            for i in 0..6 {
                let j = (i + 1) % 6;
                faces.push(Face {
                    ring: vec![i, j, j + 6, i + 6],
                    a: 0,
                    b: if i == 2 || i == 3 { -2 } else { -1 },
                });
            }
            Self {
                points,
                faces,
                cells: vec![0],
                names: ["outside".into(), "wall".into()],
            }
        }

        fn volumes(&self, from: &Parents<'_>) -> Vec<f64> {
            let (m, _) =
                build_ordered(from, &self.points, &self.faces, &self.cells, &self.names).unwrap();
            m.validate().unwrap();
            Geometry::compute(&m).cell_volume
        }
    }

    fn one<'a>(zones: &'a [String]) -> Parents<'a> {
        Parents {
            zone: &[0],
            zones,
            volume: &[3.0],
            flat: 0.0,
        }
    }

    /// The cell is cut in two along the inner edge, without a new point: the
    /// plane goes through the corner on the other side.
    #[test]
    fn a_cell_round_an_inner_edge_is_cut_there() {
        let zones = ["metal".to_string()];
        let from = one(&zones);
        let mut l = Ell::new();
        let cut = |l: &mut Ell| {
            unwrap(
                &from,
                &mut l.points,
                &mut l.faces,
                &mut l.cells,
                &l.names,
                1,
            )
            .unwrap()
        };
        assert!(cut(&mut l));
        assert_eq!((l.cells.len(), l.points.len()), (2, 12));
        for v in l.volumes(&from) {
            assert!((v - 1.5).abs() < 1e-12, "{v}");
        }
        assert!(!cut(&mut l));
    }

    /// The pyramids fill the cell, and each is in order.
    #[test]
    fn a_cell_is_taken_apart_into_pyramids() {
        let zones = ["metal".to_string()];
        let from = one(&zones);
        let mut l = Ell::new();
        let mut whole = vec![true];
        let any = star(
            &from,
            &mut l.points,
            &mut l.faces,
            &mut l.cells,
            &mut whole,
            &l.names,
            &[true],
        );
        assert!(any.unwrap());
        assert_eq!(whole, [false; 8]);
        let v = l.volumes(&from);
        assert!(v.iter().all(|&v| v > 0.0), "{v:?}");
        assert!((v.iter().sum::<f64>() - 3.0).abs() < 1e-12, "{v:?}");
        let bad = refused(&from, &l.points, &l.faces, &l.cells, &l.names).unwrap();
        assert_eq!(bad, [false; 8]);
    }

    /// No point is below all faces of a cell that turns two corners.
    #[test]
    fn a_cell_with_no_point_below_all_its_faces() {
        let side = |s: P3, x: P3| (0, s, x);
        let sides = [
            side([1.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
            side([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        ];
        assert!(below([0.5, 0.0, 0.0], &sides, 1.0).is_none());
        let sides = [
            side([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            side([-1.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        ];
        let x = below([0.9, 0.0, 0.0], &sides, 1.0).unwrap();
        assert!((x[0] - 0.5).abs() < 0.02, "{x:?}");
    }
}
