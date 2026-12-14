//! Blocks that connect the blocks there are, and the weld of two faces
//! (BS-41; MurmelCraft's stage M4 "Connect", the rest of stage K4): the
//! editor's Connect tool clicks two outside faces. Two faces apart get a
//! block between them, a bridge on their eight corners; two faces that
//! share an edge get a block in the corner between them, whose two
//! missing corners complete the parallelograms and settle on a corner of
//! the blocking, a line or the wall; a gap whose twelve edges are all
//! block edges already is filled by one block on its eight corners. The
//! weld puts one face's four corners onto the other's in one edit
//! (MurmelCraft BE-26), so the two blocks share the face.
//!
//! The corners of the second face go over the first's with the least
//! twist: of the four ways to pair two rings that face each other (each
//! wound as seen from outside its block, so one turns against the other),
//! the one whose pairs are shortest. A bridge or a weld so never folds a
//! block by its pairing. Where the joined chains disagree on their cell
//! counts, the first face's count wins (a bridge) or the face welded
//! onto keeps its counts (a weld).

use std::collections::BTreeSet;

use mesh_core::block::face_key;
use mesh_core::geometry::Vec3;
use serde::{Deserialize, Serialize};

use super::{
    Built, Corner, a3, block_of_faces, edge_counts, mean, mean_side, newell, outward_normal, run,
    v3, without_walls,
};
use crate::BlockError;
use crate::edit::{Edit, axis_edges, face_users, face_vertices, key, refused};
use crate::file::TopologyFile;
use crate::wall::{Snap, Walls};

/// A new corner of a corner fill settles on a corner of the blocking, a
/// line or the wall this close to where the parallelogram puts it (share
/// of the two faces' mean side).
const SETTLE: f64 = 0.12;

/// What a connecting block is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Joint {
    /// A block between two faces apart, on their eight corners.
    Bridge,
    /// A block in the corner between two faces that share an edge.
    Corner,
    /// A block filling a gap whose twelve edges were all block edges.
    Gap,
}

/// An outside face of a block as the connecting ways take it: the block,
/// its four corners wound as seen from outside the block, and its unit
/// outward normal.
#[derive(Clone, Copy, Debug)]
struct Outside {
    block: usize,
    ring: [usize; 4],
    normal: Vec3,
}

fn named(f: &[usize; 4]) -> String {
    format!("{}-{}-{}-{}", f[0], f[1], f[2], f[3])
}

/// The outside face `face` (its corners in any order round it, or in any
/// order at all) of the block it belongs to, or why it is none.
fn outside(file: &TopologyFile, face: [usize; 4]) -> Result<Outside, BlockError> {
    if let Some(v) = face.iter().find(|&&v| v >= file.vertices.len()) {
        return Err(refused(format!(
            "face {} names corner {v}, which does not exist (the file has {})",
            named(&face),
            file.vertices.len()
        )));
    }
    let k = face_key(face);
    let owner = (0..file.blocks.len()).find_map(|b| {
        (0..6)
            .map(|g| face_vertices(&file.blocks[b].vertices, g))
            .find(|f| face_key(*f) == k)
            .map(|f| (b, f))
    });
    let Some((block, wound)) = owner else {
        return Err(refused(format!(
            "face {} is no face of a block",
            named(&face)
        )));
    };
    if face_users(file, k) > 1 {
        return Err(refused(format!(
            "face {} is shared by two blocks already",
            named(&face)
        )));
    }
    let normal = outward_normal(file, block, wound)
        .ok_or_else(|| refused(format!("face {} has no normal", named(&face))))?;
    let p = wound.map(|v| v3(file.vertices[v]));
    let ring = if newell(&p).dot(normal) < 0.0 {
        [wound[0], wound[3], wound[2], wound[1]]
    } else {
        wound
    };
    Ok(Outside {
        block,
        ring,
        normal,
    })
}

/// The corners of ring `b` in the order that puts each across from the
/// corner of ring `a` at the same place, for two rings that face each
/// other (each wound as seen from outside its block): of the four ways
/// that turn one ring against the other, the one whose pairs are
/// shortest.
fn facing(file: &TopologyFile, a: [usize; 4], b: [usize; 4]) -> [usize; 4] {
    let p = |v: usize| v3(file.vertices[v]);
    let over = |turn: usize, k: usize| b[(turn + 4 - k) % 4];
    let cost = |turn: usize| {
        (0..4)
            .map(|k| (p(a[k]) - p(over(turn, k))).length())
            .sum::<f64>()
    };
    let turn = (0..4)
        .min_by(|x, y| cost(*x).total_cmp(&cost(*y)))
        .unwrap_or(0);
    [0, 1, 2, 3].map(|k| over(turn, k))
}

/// Every block edge of the file, by its vertex pair.
fn all_edges(file: &TopologyFile) -> BTreeSet<(usize, usize)> {
    (0..file.blocks.len())
        .flat_map(|b| axis_edges(file, b).into_iter().flatten())
        .collect()
}

/// Whether the twelve edges of a block on the lower ring `lower` and the
/// upper ring `upper` (paired corner by corner) are all edges of blocks
/// in `file`: the gap they enclose is closed by faces all round.
fn closed(file: &TopologyFile, lower: [usize; 4], upper: [usize; 4]) -> bool {
    let edges = all_edges(file);
    (0..4).all(|k| {
        let n = (k + 1) % 4;
        edges.contains(&key(lower[k], lower[n]))
            && edges.contains(&key(upper[k], upper[n]))
            && edges.contains(&key(lower[k], upper[k]))
    })
}

/// The far corners of the closed gap behind the outside face `face`, if
/// one lies there: four corners of the blocking, each joined by a block
/// edge to its corner of the face and on the face's outer side, joined
/// to each other by block edges round the gap, and standing on no block
/// yet; `far[k]` is across from `face[k]` (in the order given). Of
/// several such gaps, the nearest.
pub fn gap_behind(file: &TopologyFile, face: [usize; 4]) -> Option<[usize; 4]> {
    let o = outside(file, face).ok()?;
    let p = |v: usize| v3(file.vertices[v]);
    let ring = o.ring;
    let centre = mean(&ring.map(p));
    let side = mean_side(&ring.map(p));
    let edges = all_edges(file);
    let ahead = |v: usize| (p(v) - centre).dot(o.normal) > 1e-6 * side;
    let candidates: Vec<Vec<usize>> = ring
        .iter()
        .map(|&c| {
            edges
                .iter()
                .filter_map(|&(x, y)| {
                    if x == c {
                        Some(y)
                    } else if y == c {
                        Some(x)
                    } else {
                        None
                    }
                })
                .filter(|&v| !ring.contains(&v) && ahead(v))
                .collect()
        })
        .collect();
    let blocks: BTreeSet<[usize; 8]> = file
        .blocks
        .iter()
        .map(|b| {
            let mut s = b.vertices;
            s.sort_unstable();
            s
        })
        .collect();
    let mut best: Option<([usize; 4], f64)> = None;
    for &g0 in &candidates[0] {
        for &g1 in &candidates[1] {
            for &g2 in &candidates[2] {
                for &g3 in &candidates[3] {
                    let g = [g0, g1, g2, g3];
                    if g.iter().collect::<BTreeSet<_>>().len() < 4
                        || (0..4).any(|k| !edges.contains(&key(g[k], g[(k + 1) % 4])))
                    {
                        continue;
                    }
                    let mut s = [ring[0], ring[1], ring[2], ring[3], g0, g1, g2, g3];
                    s.sort_unstable();
                    if blocks.contains(&s) {
                        continue;
                    }
                    let d = (0..4).map(|k| (p(g[k]) - p(ring[k])).length()).sum::<f64>();
                    if best.is_none_or(|(_, e)| d < e) {
                        best = Some((g, d));
                    }
                }
            }
        }
    }
    let (far, _) = best?;
    // back to the order the face was given in
    Some(face.map(|v| far[ring.iter().position(|&r| r == v).unwrap_or(0)]))
}

/// Fill the closed gap behind the outside face `face` ([`gap_behind`])
/// with one block on its eight corners; its faces against blocks become
/// shared, the others are sorted onto a wall or `open`.
pub fn fill_gap(
    file: &TopologyFile,
    walls: &Walls,
    face: [usize; 4],
    cells: usize,
) -> Result<Built, BlockError> {
    let o = outside(file, face)?;
    let far = gap_behind(file, o.ring).ok_or_else(|| {
        refused(format!(
            "no closed gap lies behind face {}: the gap's twelve edges must all be edges of blocks",
            named(&face)
        ))
    })?;
    block_of_faces(
        file,
        walls,
        &o.ring.map(|corner| Corner::Old { corner }),
        &far.map(|corner| Corner::Old { corner }),
        cells,
    )
}

/// Where a new corner put at `at` goes: onto a corner of the blocking
/// (other than `except`) within `reach`, else onto the nearest line
/// corner, line or wall within `reach` of a surface of the file, tied
/// there, else free where it is.
fn settle(file: &TopologyFile, walls: &Walls, at: Vec3, reach: f64, except: &[usize]) -> Corner {
    let near = file
        .vertices
        .iter()
        .enumerate()
        .filter(|(v, _)| !except.contains(v))
        .map(|(v, q)| (v, (v3(*q) - at).length()))
        .filter(|t| t.1 < reach)
        .min_by(|a, b| a.1.total_cmp(&b.1));
    if let Some((corner, _)) = near {
        return Corner::Old { corner };
    }
    let on = walls
        .iter()
        .filter(|w| file.surfaces.iter().any(|s| s.name == w.name()))
        .filter_map(|w| w.closest(at).map(|q| (w, q)))
        .filter(|(_, q)| q.distance < reach)
        .min_by(|a, b| a.1.distance.total_cmp(&b.1.distance))
        .and_then(|(w, q)| w.snap(q.point, &Snap::new(reach)).map(|s| (w, s)));
    match on {
        Some((w, s)) => Corner::New {
            at: a3(s.point),
            tie: Some(s.tie(w.name())),
        },
        None => Corner::New {
            at: a3(at),
            tie: None,
        },
    }
}

/// A block that connects the outside faces `a` and `b` of blocks (the
/// Connect tool's two clicks): two faces apart get a bridge on their
/// eight corners ([`Joint::Gap`] when its twelve edges were all block
/// edges); two faces that share an edge and look into one corner get a
/// block there, whose two other corners complete the parallelograms and
/// settle on a corner of the blocking, a line or the wall within reach.
/// Faces that share one corner or three are refused, and so is a face
/// twice.
pub fn connect(
    file: &TopologyFile,
    walls: &Walls,
    a: [usize; 4],
    b: [usize; 4],
    cells: usize,
) -> Result<(Built, Joint), BlockError> {
    let fa = outside(file, a)?;
    let fb = outside(file, b)?;
    let shared: Vec<usize> = fa
        .ring
        .iter()
        .copied()
        .filter(|v| fb.ring.contains(v))
        .collect();
    let p = |v: usize| v3(file.vertices[v]);
    match shared.len() {
        0 => {
            let upper = facing(file, fa.ring, fb.ring);
            let joint = if closed(file, fa.ring, upper) {
                Joint::Gap
            } else {
                Joint::Bridge
            };
            let built = block_of_faces(
                file,
                walls,
                &fa.ring.map(|corner| Corner::Old { corner }),
                &upper.map(|corner| Corner::Old { corner }),
                cells,
            )?;
            Ok((built, joint))
        }
        2 => {
            // each ring turned to start with the shared edge
            let turned = |r: [usize; 4]| {
                (0..4)
                    .map(|k| [r[k], r[(k + 1) % 4], r[(k + 2) % 4], r[(k + 3) % 4]])
                    .find(|t| shared.contains(&t[0]) && shared.contains(&t[1]))
            };
            let (Some(ra), Some(rb)) = (turned(fa.ring), turned(fb.ring)) else {
                return Err(refused(
                    "these two faces touch at two corners, but not along an edge",
                ));
            };
            let (s0, s1, a1, a0) = (ra[0], ra[1], ra[2], ra[3]);
            let (b0, b1) = if rb[0] == s0 {
                (rb[3], rb[2])
            } else {
                (rb[2], rb[3])
            };
            // each face reaches out to the side the other looks to
            let reach_b = ((p(b0) - p(s0)) + (p(b1) - p(s1))).dot(fa.normal);
            let reach_a = ((p(a0) - p(s0)) + (p(a1) - p(s1))).dot(fb.normal);
            let side = 0.5 * (mean_side(&fa.ring.map(p)) + mean_side(&fb.ring.map(p)));
            if reach_a <= 1e-6 * side || reach_b <= 1e-6 * side {
                return Err(refused(
                    "these two faces share an edge but do not look into one corner",
                ));
            }
            let except = [s0, s1, a0, a1, b0, b1];
            let far = |x: usize, y: usize, s: usize| {
                settle(file, walls, p(x) + p(y) - p(s), SETTLE * side, &except)
            };
            let lower = [
                Corner::Old { corner: s0 },
                Corner::Old { corner: a0 },
                far(a0, b0, s0),
                Corner::Old { corner: b0 },
            ];
            let upper = [
                Corner::Old { corner: s1 },
                Corner::Old { corner: a1 },
                far(a1, b1, s1),
                Corner::Old { corner: b1 },
            ];
            if let (Corner::Old { corner: x }, Corner::Old { corner: y }) = (&lower[2], &upper[2])
                && x == y
            {
                return Err(refused(
                    "both far corners of the corner fill settle on one corner of the blocking",
                ));
            }
            Ok((
                block_of_faces(file, walls, &lower, &upper, cells)?,
                Joint::Corner,
            ))
        }
        4 => Err(refused("that is the same face twice")),
        _ => Err(refused(
            "a block fits between two faces apart or two faces that share an edge; these share one corner or three",
        )),
    }
}

/// Weld the outside face `from` onto the outside face `onto`: each corner
/// of `from` goes onto the corner of `onto` across from it (paired with
/// the least twist), in one [`Edit::WeldVertices`], so the two blocks
/// share the face; `onto`'s corners keep their places and ties, and
/// `from`'s go (the corners after them are numbered down). Where the
/// chains joined across the face disagree on their counts, `onto`'s
/// count wins. Refused for a face onto itself, two faces of one block,
/// and faces whose shared corners the weld would pull apart.
pub fn weld_faces(
    file: &TopologyFile,
    from: [usize; 4],
    onto: [usize; 4],
) -> Result<Built, BlockError> {
    let base = without_walls(file);
    let fa = outside(&base, from)?;
    let fb = outside(&base, onto)?;
    if face_key(fa.ring) == face_key(fb.ring) {
        return Err(refused("a face cannot be welded onto itself"));
    }
    if fa.block == fb.block {
        return Err(refused(format!(
            "faces {} and {} are both faces of block {}: welding them would flatten it",
            named(&from),
            named(&onto),
            fa.block
        )));
    }
    let to = facing(&base, fa.ring, fb.ring);
    if (0..4).any(|k| {
        (fb.ring.contains(&fa.ring[k]) && to[k] != fa.ring[k])
            || (fa.ring.contains(&to[k]) && to[k] != fa.ring[k])
    }) {
        return Err(refused(format!(
            "faces {} and {} share corners that the weld would pull apart",
            named(&from),
            named(&onto)
        )));
    }
    let pairs: Vec<[usize; 2]> = (0..4)
        .filter(|&k| fa.ring[k] != to[k])
        .map(|k| [fa.ring[k], to[k]])
        .collect();
    // the counts across the face: onto's win, along both of its directions
    let counts = edge_counts(&base);
    let mut fixes = Vec::new();
    for k in 0..2 {
        let kept = [to[k], to[k + 1]];
        let gone = [fa.ring[k], fa.ring[k + 1]];
        if let (Some(&c), Some(&d)) = (
            counts.get(&key(kept[0], kept[1])),
            counts.get(&key(gone[0], gone[1])),
        ) && c != d
        {
            fixes.push((kept, c));
        }
    }
    let mut edits = vec![Edit::WeldVertices { pairs }];
    // after the weld the kept corners are numbered down past the removed
    let removed: BTreeSet<usize> = fa
        .ring
        .iter()
        .copied()
        .filter(|v| !fb.ring.contains(v))
        .collect();
    let renumber = |v: usize| v - removed.iter().filter(|&&r| r < v).count();
    edits.extend(fixes.into_iter().map(|(e, cells)| Edit::SetCount {
        edge: e.map(renumber),
        cells,
    }));
    let (after, _) = run(&base, &edits)?;
    Ok(Built {
        edits,
        file: after,
        blocks: Vec::new(),
        corners: Vec::new(),
        way: None,
        stop: None,
        distance: 0.0,
    })
}

/// The six faces of block `b` as quads of points, each wound as seen
/// from outside the block: what the editor draws for the block a
/// connection would build, before it is built.
pub fn block_quads(file: &TopologyFile, b: usize) -> Vec<[[f64; 3]; 4]> {
    let Some(block) = file.blocks.get(b) else {
        return Vec::new();
    };
    (0..6)
        .filter_map(|g| {
            let f = face_vertices(&block.vertices, g);
            let n = outward_normal(file, b, f)?;
            let p = f.map(|v| v3(file.vertices[v]));
            let f = if newell(&p).dot(n) < 0.0 {
                [f[0], f[3], f[2], f[1]]
            } else {
                f
            };
            Some(f.map(|v| file.vertices[v]))
        })
        .collect()
}
