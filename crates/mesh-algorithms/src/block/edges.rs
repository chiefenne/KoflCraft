//! Keep or relax: the class of every edge of a block surface (virtual
//! topology, B2 step 3, BS-07).
//!
//! A CAD model has more edges than the flow cares about. A cylinder that
//! Fusion splits in two halves has two split lines, a tangent fillet has
//! two border edges where nothing bends, and a narrow chamfer or a short
//! sliver edge is smaller than a grid cell. A block grid that had to keep
//! every one of them would need a block edge on each. So every edge where
//! two faces of a surface meet (every inner STEP edge; every crease of an
//! STL) gets a class:
//!
//! - **keep**: the edge is exact. A straight block edge whose ends lie on
//!   it follows it, and grid nodes on it slide only along it.
//! - **relax**: the two faces act as one surface. Nodes are projected onto
//!   whichever face is nearest and slide across the edge; the grid's faces
//!   cut across it by their chord.
//!
//! The class is proposed automatically from the edge's angle and size and
//! the engineer confirms or flips it (`block.set_edges`). The rules, in
//! order (`SHARP_DEG` = 30° is the angle at which the smoothers already
//! treat a wall corner as sharp):
//!
//! 1. both sides are one face (a seam): relax;
//! 2. the faces meet tangentially (below [`TANGENT_DEG`]) on one surface:
//!    relax (a split line);
//! 3. tangentially on two surfaces: relax (a fillet's border);
//! 4. at no more than `SHARP_DEG`: relax (a shallow kink);
//! 5. sharper, but the chain of sharp edges it belongs to is shorter than
//!    the grid's cell there: relax (a sliver edge);
//! 6. sharper, but one of its faces is narrower than the cell (2 × area /
//!    perimeter): relax (a narrow face);
//! 7. otherwise keep.
//!
//! The cell there is the spacing of the nearest block face listed under
//! the surface (its edge chords over their cell counts): a feature smaller
//! than a cell cannot be resolved by the grid anyway, and the proposal
//! follows the grid when it is refined. Feature-edge classification by
//! dihedral angle is textbook (Hubeli and Gross 2001); merging faces
//! across edges the mesh need not resolve is the virtual topology of CAD
//! meshers (Sheffer, Blacker, Bercovier, *Virtual topology operators for
//! meshing*, IJCGA 10(3), 2000), here decided per edge and built clean
//! room (LIC-03).

use std::collections::HashMap;

use mesh_core::block::{BlockTopology, CadEdge, Surface, face_key};
use mesh_core::geometry::Vec3;

use super::attach::{SHARP_DEG, unit};
use super::face_vertices;

/// Faces meeting at less than this angle (degrees) meet tangentially.
pub const TANGENT_DEG: f64 = 1.0;

/// Keep an edge exact or let the grid cross it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeClass {
    Keep,
    Relax,
}

impl EdgeClass {
    pub fn word(self) -> &'static str {
        match self {
            Self::Keep => "keep",
            Self::Relax => "relax",
        }
    }
}

/// One edge of a surface with its class.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassifiedEdge {
    /// The STEP file's edge number, or the STL crease's number.
    pub id: usize,
    /// The class in use: the engineer's where they chose one, else `auto`.
    pub class: EdgeClass,
    /// The automatic proposal and why.
    pub auto: EdgeClass,
    pub reason: String,
    /// Whether the engineer chose the class (keep or relax lists).
    pub by_engineer: bool,
    /// The largest angle between the faces' outward normals (degrees).
    pub angle_deg: f64,
    pub length: f64,
    /// The file's face numbers on both sides (STEP only).
    pub faces: Option<[usize; 2]>,
    /// The grid's cell size there, if the surface has block faces.
    pub cell: Option<f64>,
    /// A point halfway along the edge.
    pub mid: Vec3,
}

/// What the class of an edge is decided from.
#[derive(Clone, Debug)]
pub struct EdgeFacts {
    pub id: usize,
    pub angle_deg: f64,
    pub length: f64,
    /// The length of the chain of sharp edges (> `SHARP_DEG`) it is part
    /// of (its own length when it is not sharp).
    pub run: f64,
    /// Both sides are one face.
    pub seam: bool,
    pub same_surface: bool,
    /// The face numbers and widths of both sides (STEP only).
    pub faces: Option<([usize; 2], [f64; 2])>,
    pub mid: Vec3,
}

/// A length for a reason: in mm when below a metre.
fn size(x: f64) -> String {
    if x < 1.0 {
        format!("{:.3} mm", x * 1e3)
    } else {
        format!("{x:.3} m")
    }
}

/// The automatic class of an edge and why (rules 1 to 7 above); `cell` is
/// the grid's cell size there (no size rule without it).
pub fn propose(f: &EdgeFacts, cell: Option<f64>) -> (EdgeClass, String) {
    use EdgeClass::{Keep, Relax};
    if f.seam {
        return (Relax, "seam: both sides are one face".into());
    }
    if f.angle_deg < TANGENT_DEG && f.same_surface {
        return (Relax, "split line: both faces lie on one surface".into());
    }
    if f.angle_deg < TANGENT_DEG {
        return (
            Relax,
            "tangent: the faces meet smoothly (a fillet's border, a pipe into its bend)".into(),
        );
    }
    if f.angle_deg <= SHARP_DEG {
        return (
            Relax,
            format!(
                "shallow: the faces meet at {:.1}°, not above {SHARP_DEG:.0}°",
                f.angle_deg
            ),
        );
    }
    if let Some(h) = cell {
        if f.run < h {
            return (
                Relax,
                format!(
                    "sliver: {} long, shorter than a cell there ({})",
                    size(f.run),
                    size(h)
                ),
            );
        }
        if let Some((faces, widths)) = f.faces {
            let k = if widths[0] <= widths[1] { 0 } else { 1 };
            if widths[k] < h {
                return (
                    Relax,
                    format!(
                        "narrow face: face {} is {} wide, narrower than a cell there ({})",
                        faces[k],
                        size(widths[k]),
                        size(h)
                    ),
                );
            }
        }
    }
    (
        Keep,
        format!("sharp: the faces meet at {:.1}°", f.angle_deg),
    )
}

/// The classes of a surface's edges: the proposal, overridden by the
/// engineer's `keep` and `relax` lists; `cells` are the block faces on
/// the surface (centre, spacing).
pub fn classify(
    facts: &[EdgeFacts],
    cells: &[(Vec3, f64)],
    keep: &[usize],
    relax: &[usize],
) -> Vec<ClassifiedEdge> {
    facts
        .iter()
        .map(|f| {
            let cell = cells
                .iter()
                .min_by(|a, b| (a.0 - f.mid).length().total_cmp(&(b.0 - f.mid).length()))
                .map(|c| c.1);
            let (auto, reason) = propose(f, cell);
            let chosen = if keep.contains(&f.id) {
                Some(EdgeClass::Keep)
            } else if relax.contains(&f.id) {
                Some(EdgeClass::Relax)
            } else {
                None
            };
            ClassifiedEdge {
                id: f.id,
                class: chosen.unwrap_or(auto),
                auto,
                reason,
                by_engineer: chosen.is_some(),
                angle_deg: f.angle_deg,
                length: f.length,
                faces: f.faces.map(|x| x.0),
                cell,
                mid: f.mid,
            }
        })
        .collect()
}

/// The facts of the inner edges of an exact face set; the run of a sharp
/// edge is the length of its chain of sharp edges.
pub fn cad_facts(edges: &[CadEdge], chains: &[(Vec<(usize, bool)>, bool)]) -> Vec<EdgeFacts> {
    let length: HashMap<usize, f64> = edges.iter().map(|e| (e.id, e.length)).collect();
    let mut run: HashMap<usize, f64> = HashMap::new();
    for (chain, _) in chains {
        let total: f64 = chain
            .iter()
            .map(|(id, _)| length.get(id).copied().unwrap_or(0.0))
            .sum();
        for (id, _) in chain {
            run.insert(*id, total);
        }
    }
    edges
        .iter()
        .map(|e| EdgeFacts {
            id: e.id,
            angle_deg: e.angle_deg,
            length: e.length,
            run: run.get(&e.id).copied().unwrap_or(e.length),
            seam: e.faces[0] == e.faces[1],
            same_surface: e.same_surface,
            faces: Some((e.faces, e.widths)),
            mid: e.mid,
        })
        .collect()
}

/// The ids of the sharp edges (above `SHARP_DEG`, not seams) of a set.
pub fn sharp_ids(edges: &[CadEdge]) -> Vec<usize> {
    edges
        .iter()
        .filter(|e| e.angle_deg > SHARP_DEG && e.faces[0] != e.faces[1])
        .map(|e| e.id)
        .collect()
}

/// The facts of the creases of an STL surface: crease `i` is chain `i`
/// (vertex indices) of `feature_chains`, its angle the largest dihedral
/// along it.
pub fn stl_facts(
    vertices: &[Vec3],
    triangles: &[[usize; 3]],
    chains: &[(Vec<usize>, bool)],
) -> Vec<EdgeFacts> {
    let mut by_edge: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, t) in triangles.iter().enumerate() {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            if a != b {
                by_edge.entry((a.min(b), a.max(b))).or_default().push(k);
            }
        }
    }
    let normal = |k: usize| {
        let t = triangles[k];
        unit((vertices[t[1]] - vertices[t[0]]).cross(vertices[t[2]] - vertices[t[0]]))
    };
    chains
        .iter()
        .enumerate()
        .map(|(id, (chain, closed))| {
            let mut pairs: Vec<(usize, usize)> = chain.windows(2).map(|w| (w[0], w[1])).collect();
            if *closed && chain.len() > 2 {
                pairs.push((chain[chain.len() - 1], chain[0]));
            }
            let mut angle: f64 = 0.0;
            let mut length = 0.0;
            for &(a, b) in &pairs {
                length += (vertices[b] - vertices[a]).length();
                let ts = by_edge.get(&(a.min(b), a.max(b)));
                let deg = match ts.map(|v| v.as_slice()) {
                    Some([s, t]) => match (normal(*s), normal(*t)) {
                        (Some(m), Some(n)) => m.dot(n).clamp(-1.0, 1.0).acos().to_degrees(),
                        _ => 0.0,
                    },
                    // more than two triangles: a non-manifold edge is sharp
                    _ => 180.0,
                };
                angle = angle.max(deg);
            }
            // the point halfway along
            let mut mid = vertices[chain[0]];
            let mut walked = 0.0;
            for &(a, b) in &pairs {
                let l = (vertices[b] - vertices[a]).length();
                if walked + l >= 0.5 * length && l > 0.0 {
                    let w = (0.5 * length - walked) / l;
                    mid = vertices[a] + (vertices[b] - vertices[a]) * w;
                    break;
                }
                walked += l;
            }
            EdgeFacts {
                id,
                angle_deg: angle,
                length,
                run: length,
                seam: false,
                same_surface: false,
                faces: None,
                mid,
            }
        })
        .collect()
}

/// The block faces listed under each mesh surface of a topology, as
/// (centre, spacing): the mean of the face's edge chords over their cell
/// counts. Index as in [`BlockTopology::meshes`].
pub fn mesh_cells(t: &BlockTopology) -> Vec<Vec<(Vec3, f64)>> {
    let mut out = vec![Vec::new(); t.meshes.len()];
    let mut listed: HashMap<[usize; 4], usize> = HashMap::new();
    for spec in &t.surfaces {
        if let Surface::Mesh { index } = spec.surface
            && index < out.len()
        {
            for f in &spec.faces {
                listed.insert(face_key(*f), index);
            }
        }
    }
    for b in &t.blocks {
        for (f, &(_, _, a1, a2)) in mesh_core::block::BLOCK_FACES.iter().enumerate() {
            let c = face_vertices(&b.vertices, f);
            let Some(&m) = listed.get(&face_key(c)) else {
                continue;
            };
            let Some(p) = c
                .iter()
                .map(|&v| t.vertices.get(v).copied())
                .collect::<Option<Vec<Vec3>>>()
            else {
                continue;
            };
            let (n1, n2) = (b.cells[a1].max(1) as f64, b.cells[a2].max(1) as f64);
            // corners (0,0), (1,0), (1,1), (0,1) on the two free axes
            let spacing = ((p[1] - p[0]).length() / n1
                + (p[2] - p[3]).length() / n1
                + (p[2] - p[1]).length() / n2
                + (p[3] - p[0]).length() / n2)
                / 4.0;
            let centre = (p[0] + p[1] + p[2] + p[3]) * 0.25;
            out[m].push((centre, spacing));
        }
    }
    out
}

/// The edges of one STL or STEP surface of a topology with their classes,
/// and how much of each kept edge the block edges follow.
#[derive(Clone, Debug)]
pub struct SurfaceEdges {
    /// The surface's name and whether it is a STEP surface.
    pub name: String,
    pub step: bool,
    pub edges: Vec<ClassifiedEdge>,
    /// For each edge id kept: the share of its chain's length (between
    /// corners) that straight block edges run along (0 to 1).
    pub followed: HashMap<usize, f64>,
}

/// The keep-or-relax classes of every STL and STEP surface of a topology
/// (`block.check`), with the share of each kept chain a block edge runs
/// along: a kept edge without block edges on it cannot hold the grid.
pub fn report(t: &BlockTopology) -> Vec<SurfaceEdges> {
    let meshes = super::grid::mesh_surfaces(t);
    let on_mesh = super::grid::edges_on_meshes(t);
    let mut out = Vec::new();
    for spec in &t.surfaces {
        let Surface::Mesh { index } = spec.surface else {
            continue;
        };
        let (Some(m), Some(tri)) = (t.meshes.get(index), meshes.get(index)) else {
            continue;
        };
        let Some(classes) = tri.edge_classes() else {
            continue;
        };
        let curves = tri.feature_curves(SHARP_DEG);
        let ids = tri.curve_ids().unwrap_or_default();
        let tol = super::MESH_VERTEX_TOLERANCE * m.diagonal();
        let mut covered = vec![0.0; curves.len()];
        let mut keys: Vec<&(usize, usize)> = on_mesh
            .iter()
            .filter(|(_, mi)| **mi == index)
            .map(|(k, _)| k)
            .collect();
        keys.sort_unstable();
        for &(a, b) in keys {
            let shape = t
                .edges
                .iter()
                .find(|e| super::edge_key(e.vertices[0], e.vertices[1]) == (a, b))
                .map(|e| (e.vertices[0], e.vertices[1], e.curve.clone()));
            let (Some(&pa), Some(&pb)) = (t.vertices.get(a), t.vertices.get(b)) else {
                continue;
            };
            let Some((c, path)) = super::grid::feature_path(&curves, pa, pb, tol) else {
                continue;
            };
            // a curved block edge counts where it lies on the kept edge
            if let Some((from, to, curve)) = shape
                && !matches!(curve, mesh_core::block::Curve::Line)
            {
                let Ok(ev) =
                    super::distribution::Evaluator::new(t.vertices[from], t.vertices[to], &curve)
                else {
                    continue;
                };
                let on = (1..8).all(|k| {
                    let p = ev.at(k as f64 / 8.0);
                    curves[c]
                        .closest(p)
                        .is_some_and(|q| (q.point - p).length() <= tol)
                });
                if !on {
                    continue;
                }
            }
            covered[c] += path.windows(2).map(|w| (w[1] - w[0]).length()).sum::<f64>();
        }
        let mut followed = HashMap::new();
        for (c, curve) in curves.iter().enumerate() {
            let n = curve.segment_count();
            let steps = 32 * n;
            let length: f64 = (0..steps)
                .map(|k| {
                    let u = |k: usize| (n * k) as f64 / steps as f64;
                    (curve.at(u(k + 1)) - curve.at(u(k))).length()
                })
                .sum();
            let share = if length > 0.0 {
                (covered[c] / length).min(1.0)
            } else {
                0.0
            };
            for id in ids.get(c).map(Vec::as_slice).unwrap_or_default() {
                followed.insert(*id, share);
            }
        }
        out.push(SurfaceEdges {
            name: spec.name.clone(),
            step: m.cad.is_some(),
            edges: classes.to_vec(),
            followed,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn facts(angle: f64, length: f64) -> EdgeFacts {
        EdgeFacts {
            id: 0,
            angle_deg: angle,
            length,
            run: length,
            seam: false,
            same_surface: false,
            faces: Some(([3, 4], [0.5, 0.5])),
            mid: Vec3::ZERO,
        }
    }

    /// Invariant: the rules give each kind of edge its class: a split line
    /// and a fillet border and a 20° kink are relaxed, a 90° edge is kept,
    /// and a 90° edge shorter than a cell, or beside a face narrower than
    /// a cell, is relaxed, with the sizes in the reason; without a cell
    /// size no size rule applies. A rule order that tested size before
    /// angle would call every short tangent edge a sliver; one without
    /// widths would keep both borders of a 0.3 mm chamfer.
    #[test]
    fn rules_give_each_kind_of_edge_its_class() {
        use EdgeClass::{Keep, Relax};
        let mut split = facts(0.0, 1.0);
        split.same_surface = true;
        let (c, why) = propose(&split, Some(0.1));
        assert_eq!(c, Relax);
        assert!(why.starts_with("split line"), "{why}");
        let (c, why) = propose(&facts(0.2, 1.0), Some(0.1));
        assert!(c == Relax && why.starts_with("tangent"), "{why}");
        let (c, why) = propose(&facts(20.0, 1.0), Some(0.1));
        assert!(c == Relax && why.starts_with("shallow"), "{why}");
        let (c, why) = propose(&facts(90.0, 1.0), Some(0.1));
        assert!(c == Keep && why.starts_with("sharp"), "{why}");
        let (c, why) = propose(&facts(90.0, 0.05), Some(0.1));
        assert_eq!(c, Relax);
        assert!(
            why.contains("50.000 mm") && why.contains("100.000 mm"),
            "{why}"
        );
        let mut chamfer = facts(45.0, 1.0);
        chamfer.faces = Some(([3, 4], [0.5, 0.0003]));
        let (c, why) = propose(&chamfer, Some(0.002));
        assert!(
            c == Relax && why.contains("face 4 is 0.300 mm wide"),
            "{why}"
        );
        assert_eq!(propose(&chamfer, None).0, Keep);
        let mut seam = facts(0.0, 1.0);
        seam.seam = true;
        assert!(propose(&seam, Some(0.1)).1.starts_with("seam"));
    }

    /// Invariant: the engineer's lists override the proposal both ways,
    /// and the nearest block face gives the cell size. A classifier that
    /// took the surface's mean cell would call this 3 mm edge a sliver
    /// beside fine cells of 1 mm.
    #[test]
    fn the_engineer_overrides_and_the_nearest_cell_counts() {
        let mut a = facts(90.0, 0.003);
        a.mid = Vec3::new(0.0, 0.0, 0.0);
        let mut b = facts(0.0, 1.0);
        b.id = 1;
        let cells = [
            (Vec3::new(0.001, 0.0, 0.0), 0.001),
            (Vec3::new(1.0, 0.0, 0.0), 0.05),
        ];
        let c = classify(&[a.clone(), b.clone()], &cells, &[], &[]);
        assert_eq!(c[0].class, EdgeClass::Keep);
        assert_eq!(c[0].cell, Some(0.001));
        assert_eq!(c[1].class, EdgeClass::Relax);
        let c = classify(&[a, b], &cells, &[1], &[0]);
        assert_eq!(c[0].class, EdgeClass::Relax);
        assert_eq!(c[0].auto, EdgeClass::Keep);
        assert!(c[0].by_engineer && c[1].by_engineer);
        assert_eq!(c[1].class, EdgeClass::Keep);
    }
}
