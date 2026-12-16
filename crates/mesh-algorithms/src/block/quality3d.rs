//! Finite-volume quality of a block grid in 3D (BS-13, BS-20): the
//! non-orthogonality, growth and skewness across every inner face of the
//! hexahedra, the non-orthogonality at every boundary face and the scaled
//! Jacobian of every corner, for the whole grid and per block. The 2D
//! layout model of MB1g measures extruded topologies only; this works on
//! any grid, so the 3D trigger can judge a split.

use std::collections::HashMap;

use mesh_core::geometry::Vec3;

use super::corner_edges;
use super::grid::{BlockGrid, HEX_FACES};

/// The quality of a whole grid.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct GridQuality {
    /// Largest and mean angle (degrees) between an inner face's normal and
    /// the line through the centroids of its two cells' volumes, as a
    /// finite-volume solver measures it: the corner average of a long cell
    /// that tapers lies off its centroid, so two cells beside each other
    /// that taper opposite ways have their centroids shifted apart along
    /// the face, which their corner averages do not show.
    pub max_deg: f64,
    pub mean_deg: f64,
    /// Cells with an inner face above 70°.
    pub cells_over_70: usize,
    /// Largest angle (degrees) at a boundary face: between its normal and
    /// the line from the centroid of its cell's volume to the centroid of
    /// its area, as a finite-volume solver measures it where a face has no
    /// cell beyond it. A wall that leans against the cell's rows or a cell
    /// that tapers towards the wall shows here, not in [`Self::max_deg`],
    /// which the 3D trigger compares across a split.
    pub max_boundary_deg: f64,
    /// Largest ratio of the two centroid distances from an inner face.
    pub max_growth: f64,
    /// Largest skewness of an inner face, as a finite-volume solver
    /// measures it: the distance from the face's centroid to the point
    /// where the line through its two cell centroids crosses the face,
    /// over the distance of the two centroids. The centroids are those of
    /// the volumes and of the face's area (the faces split as the
    /// FoehnCraft hand-off splits them, a fan from the face average, each
    /// triangle weighed by its area along the face's normal), not
    /// corner averages: a thin cell that is thicker on one side has its
    /// centroid on that side and its corner average in the middle.
    pub max_skewness: f64,
    /// Hexahedron corners with a determinant ≤ 0.
    pub folded_corners: usize,
    pub min_scaled_jacobian: f64,
}

/// The quality of the cells of one block.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BlockStats {
    pub max_deg: f64,
    pub max_growth: f64,
    pub min_scaled_jacobian: f64,
}

/// The second side of a periodic pair of patches: its nodes and the
/// nodes of the first side they are the images of (`twin`, second side's
/// node to first side's), and the motion that carries a point of the
/// second side's cells back to the first side (`back`). A face of the
/// second side is then an inner face with its partner face of the first:
/// the cell behind it stands, carried back, beyond the first side.
pub struct Paired<'a> {
    pub twin: &'a HashMap<usize, usize>,
    pub back: &'a dyn Fn(Vec3) -> Vec3,
}

/// Measure a grid: the whole and every block, in the order of
/// `grid.blocks`.
pub fn measure(grid: &BlockGrid) -> (GridQuality, Vec<BlockStats>) {
    measure_paired(grid, &[])
}

/// [`measure`], with the faces of periodic pairs measured as the inner
/// faces they are (BS-26): each face of a pair's second side meets its
/// partner face of the first side, its cell carried back by the pair's
/// motion.
pub fn measure_paired(grid: &BlockGrid, pairs: &[Paired]) -> (GridQuality, Vec<BlockStats>) {
    let x = &grid.points;
    let mut block_of = vec![0usize; grid.hexes.len()];
    for (b, r) in grid.blocks.iter().enumerate() {
        let count = r.cells.iter().product::<usize>();
        block_of[r.first_cell..r.first_cell + count].fill(b);
    }
    let mut per: Vec<BlockStats> = grid
        .blocks
        .iter()
        .map(|_| BlockStats {
            max_deg: 0.0,
            max_growth: 1.0,
            min_scaled_jacobian: f64::INFINITY,
        })
        .collect();
    let mut q = GridQuality {
        max_growth: 1.0,
        min_scaled_jacobian: f64::INFINITY,
        ..GridQuality::default()
    };
    let centroid = |h: &[usize; 8]| h.iter().fold(Vec3::ZERO, |a, &v| a + x[v]) / 8.0;
    // the area vector and the centroid of a face, a fan from its average;
    // each triangle weighs with its area along the face's area vector, so
    // a warped face has its centroid where a solver puts it
    let face_area = |ring: &[usize; 4]| -> (Vec3, Vec3) {
        let m = ring.iter().fold(Vec3::ZERO, |a, &v| a + x[v]) / 4.0;
        let fan = [0, 1, 2, 3].map(|i| {
            let (a, b) = (x[ring[i]], x[ring[(i + 1) % 4]]);
            ((a - m).cross(b - m) * 0.5, (a + b + m) / 3.0)
        });
        let area = fan.iter().fold(Vec3::ZERO, |s, t| s + t.0);
        let (mut moment, mut total) = (Vec3::ZERO, 0.0);
        for (n, at) in fan {
            let w = n.dot(area);
            moment = moment + at * w;
            total += w;
        }
        (area, if total > 0.0 { moment / total } else { m })
    };
    // the centroid of a cell's volume: pyramids from its corner average
    let volume_centroid = |h: &[usize; 8]| -> Vec3 {
        let m = centroid(h);
        let (mut volume, mut moment) = (0.0, Vec3::ZERO);
        for f in HEX_FACES {
            let ring = f.map(|s| h[s]);
            let fm = ring.iter().fold(Vec3::ZERO, |a, &v| a + x[v]) / 4.0;
            for i in 0..4 {
                let (a, b) = (x[ring[i]], x[ring[(i + 1) % 4]]);
                let v = (a - m).cross(b - m).dot(fm - m) / 6.0;
                volume += v;
                moment = moment + (m + a + b + fm) * (v / 4.0);
            }
        }
        if volume != 0.0 { moment / volume } else { m }
    };
    let centroids: Vec<Vec3> = grid.hexes.iter().map(volume_centroid).collect();
    // a face of a pair's second side, as its partner face of the first
    // side (its nodes the first side's) and the motion back
    let partner = |ring: &[usize; 4]| {
        pairs.iter().find_map(|p| {
            let mut twin = [0; 4];
            for (t, v) in twin.iter_mut().zip(ring) {
                *t = *p.twin.get(v)?;
            }
            Some((twin, p.back))
        })
    };
    // per face: its cell, the corner average and the volume centroid of
    // the cell (carried back for a second side), the face's average, its
    // normal and its ring
    type Side = (usize, Vec3, Vec3, Vec3, Vec3, [usize; 4]);
    let mut faces: HashMap<[usize; 4], Side> = HashMap::new();
    let mut over = vec![false; grid.hexes.len()];
    let (mut sum, mut inner) = (0.0, 0usize);
    for (c, h) in grid.hexes.iter().enumerate() {
        let p = h.map(|v| x[v]);
        for slot in 0..8 {
            let e = corner_edges(&p, slot);
            let det = e[0].cross(e[1]).dot(e[2]);
            let l = e.map(Vec3::length);
            if det.is_nan() || det <= 0.0 {
                q.folded_corners += 1;
            }
            let sj = det / (l[0] * l[1] * l[2]);
            q.min_scaled_jacobian = q.min_scaled_jacobian.min(sj);
            let s = &mut per[block_of[c]];
            s.min_scaled_jacobian = s.min_scaled_jacobian.min(sj);
        }
        for f in HEX_FACES {
            let ring = f.map(|s| h[s]);
            // on a pair's second side the face is its partner's, wound as
            // this cell sees it, and the cell stands carried back beyond it
            let (ring, cc, vc) = match partner(&ring) {
                Some((twin, back)) => (twin, back(centroid(h)), back(centroids[c])),
                None => (ring, centroid(h), centroids[c]),
            };
            let mut key = ring;
            key.sort_unstable();
            let fc = ring.iter().fold(Vec3::ZERO, |a, &v| a + x[v]) / 4.0;
            let n = (x[ring[2]] - x[ring[0]]).cross(x[ring[3]] - x[ring[1]]);
            match faces.remove(&key) {
                None => {
                    faces.insert(key, (c, cc, vc, fc, n, ring));
                }
                Some((o, co, vo, fo, no, _)) => {
                    let d = vc - vo;
                    let deg = (no.dot(d) / (no.length() * d.length()))
                        .clamp(-1.0, 1.0)
                        .acos()
                        .to_degrees();
                    let (da, db) = ((fo - co).length(), (cc - fc).length());
                    let growth = (da / db).max(db / da);
                    sum += deg;
                    inner += 1;
                    q.max_deg = q.max_deg.max(deg);
                    q.max_growth = q.max_growth.max(growth);
                    let (area, at) = face_area(&ring);
                    let (line, to_face) = (vc - vo, at - vo);
                    let across = line.dot(area);
                    if across != 0.0 && line.length() > 0.0 {
                        let crossing = line * (to_face.dot(area) / across);
                        let skewness = (to_face - crossing).length() / line.length();
                        q.max_skewness = q.max_skewness.max(skewness);
                    }
                    if deg > 70.0 {
                        over[c] = true;
                        over[o] = true;
                    }
                    for cell in [c, o] {
                        let s = &mut per[block_of[cell]];
                        s.max_deg = s.max_deg.max(deg);
                        s.max_growth = s.max_growth.max(growth);
                    }
                }
            }
        }
    }
    // the faces left unpaired are on the boundary: from the cell's volume
    // centroid to the face's area centroid, along its outward normal
    for (_, _, vc, _, _, ring) in faces.into_values() {
        let (area, at) = face_area(&ring);
        let d = at - vc;
        let deg = (area.dot(d) / (area.length() * d.length()))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        // a face without area (NaN) leaves the largest angle as it was
        q.max_boundary_deg = q.max_boundary_deg.max(deg);
    }
    q.mean_deg = if inner > 0 { sum / inner as f64 } else { 0.0 };
    q.cells_over_70 = over.iter().filter(|&&o| o).count();
    (q, per)
}
