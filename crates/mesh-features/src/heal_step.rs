//! The problems of a STEP model as heal items (feature `step`): what
//! `mesh_step::check` finds, in the one report MurmelCraft and KoflCraft
//! show (maintainer card of 2026-12-11), with codes HEAL14 to HEAL22.
//!
//! The numbers of each kind (the words of [`HealItem::words`]):
//! `UnsharedEdge` [length]; `UnmatchedEdges` [largest distance];
//! `NonManifoldEdge` [faces]; `EdgeGap` [gap, uncertainty]; `SliverFace`
//! [width, cell size]; `TinyEdge` [length, cell size]; `OpenShell` [open
//! edges]; `FaceNotMeshed` and `StepSkipped` none. Sizes are in metres.
//! With a tessellation, an item lists the triangles of its faces (face
//! kinds) or the points and pieces of its edges (edge kinds), numbered as
//! in the tessellation, so a viewer colours exactly them.

use mesh_step::check::{StepProblem, StepProblemKind, check};
use mesh_step::step::StepBrep;
use mesh_step::tessellate::Tessellation;

use crate::heal::{HealItem, HealKind, HealReport, Repair};

fn kind_of(k: StepProblemKind) -> HealKind {
    match k {
        StepProblemKind::UnsharedEdge => HealKind::UnsharedEdge,
        StepProblemKind::UnmatchedEdges => HealKind::UnmatchedEdges,
        StepProblemKind::NonManifoldEdge => HealKind::NonManifoldEdge,
        StepProblemKind::EdgeGap => HealKind::EdgeGap,
        StepProblemKind::SliverFace => HealKind::SliverFace,
        StepProblemKind::TinyEdge => HealKind::TinyEdge,
        StepProblemKind::OpenShell => HealKind::OpenShell,
        StepProblemKind::FaceNotMeshed => HealKind::FaceNotMeshed,
        StepProblemKind::Skipped => HealKind::StepSkipped,
    }
}

/// The repair each kind gets by default: matching for edges that lie on
/// each other, nothing for what the mesh copes with (a gap within the
/// matching tolerance, a narrow face or a short edge, whose lines the
/// keep-or-relax step relaxes), the CAD model for the rest.
fn default_repair(k: StepProblemKind) -> Repair {
    match k {
        StepProblemKind::UnmatchedEdges => Repair::MatchEdges,
        StepProblemKind::EdgeGap | StepProblemKind::SliverFace | StepProblemKind::TinyEdge => {
            Repair::Keep
        }
        _ => Repair::ByHand,
    }
}

fn u32s(v: &[usize]) -> Vec<u32> {
    v.iter().map(|&x| x as u32).collect()
}

/// One STEP problem as a heal item.
pub fn heal_item(p: &StepProblem, cell_size: f64, tess: Option<&Tessellation>) -> HealItem {
    let edge_kind = matches!(
        p.kind,
        StepProblemKind::UnsharedEdge
            | StepProblemKind::UnmatchedEdges
            | StepProblemKind::NonManifoldEdge
            | StepProblemKind::EdgeGap
            | StepProblemKind::TinyEdge
    );
    let (mut triangles, mut points, mut edges) = (Vec::new(), Vec::new(), Vec::new());
    if let Some(t) = tess {
        if edge_kind {
            for &e in &p.edges {
                let pts = t.edge_points.get(e).map(Vec::as_slice).unwrap_or(&[]);
                points.extend(pts.iter().map(|&i| i as u32));
                edges.extend(pts.windows(2).map(|w| [w[0] as u32, w[1] as u32]));
            }
            points.sort_unstable();
            points.dedup();
        } else {
            triangles = (0..t.triangles.len())
                .filter(|&k| p.faces.contains(&t.face_of[k]))
                .map(|k| k as u32)
                .collect();
        }
    }
    let v = |x: mesh_step::Vec3| [x.x, x.y, x.z];
    HealItem {
        number: 0,
        kind: kind_of(p.kind),
        size: p.size,
        cell_size,
        at: v(p.at),
        bounds: p.bounds.map(v),
        triangles,
        points,
        edges,
        default_option: default_repair(p.kind),
        option: None,
        stops_mesh: p.stops_mesh,
        numbers: p.numbers.clone(),
        cad_face: u32s(&p.faces),
        cad_edge: u32s(&p.edges),
    }
}

/// The heal report of a STEP model for cells of `cell_size` (metres): its
/// problems in [`HealReport::step_problems`], numbered. With `tess` (the
/// model's tessellation, `mesh_step::tessellate`) the faces it refused are
/// items too, and items carry their triangles or edge points.
pub fn check_step(brep: &StepBrep, cell_size: f64, tess: Option<&Tessellation>) -> HealReport {
    let mut report = HealReport {
        cell_size,
        points: tess.map_or(0, |t| t.points.len()),
        triangles: tess.map_or(0, |t| t.triangles.len()),
        step_problems: check(brep, cell_size, tess)
            .iter()
            .map(|p| heal_item(p, cell_size, tess))
            .collect(),
        ..Default::default()
    };
    report.number();
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_step::step::read_step;
    use mesh_step::tessellate::{TessOptions, tessellate};

    // Keep rule (SW-18): a STEP model's problems come out as one heal
    // report, numbered from 1, each item with its code (HEAL14 and up),
    // words naming its CAD face, its CAD faces and the triangles of those
    // faces; the report reads back from JSON unchanged and an old report
    // without STEP problems still reads. Breaks when a STEP kind is
    // counted under every STEP kind (`list` returning the whole shared
    // list) or the numbers miss the STEP items.
    #[test]
    fn narrow_step_faces_are_heal_items_with_their_triangles() {
        let p = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../test-fixtures/block-bench/split_chamber.step"
        );
        let brep = read_step(&std::fs::read(p).unwrap()).unwrap();
        let t = tessellate(&brep, &[], &TessOptions::coarse(0.3));
        let r = check_step(&brep, 0.02, Some(&t));
        assert!(!r.step_problems.is_empty());
        let items: Vec<&HealItem> = r.items().collect();
        assert_eq!(items.len(), r.step_problems.len());
        for (k, i) in items.iter().enumerate() {
            assert_eq!(i.number as usize, k + 1);
            assert!(i.code() >= "HEAL14", "{}", i.code());
            assert!(!i.cad_face.is_empty());
            assert!(i.words().contains(&i.cad_face[0].to_string()) || !i.cad_edge.is_empty());
        }
        let sliver = r.list(HealKind::SliverFace);
        assert!(!sliver.is_empty());
        assert!(r.list(HealKind::UnsharedEdge).is_empty());
        for i in sliver {
            assert!(!i.triangles.is_empty());
            for &k in &i.triangles {
                assert!(i.cad_face.contains(&(t.face_of[k as usize] as u32)));
            }
            assert_eq!(i.default_option, Repair::Keep);
        }
        let json = serde_json::to_string(&r).unwrap();
        let back: HealReport = serde_json::from_str(&json).unwrap();
        assert_eq!(back, r);
        let old = serde_json::to_string(&HealReport::default()).unwrap();
        assert!(!old.contains("step_problems"));
    }
}
