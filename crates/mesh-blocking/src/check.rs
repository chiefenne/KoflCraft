//! The check of a topology (BS-05, `block.check`) and what it lists: the
//! counts, the chains, the block faces and the keep-or-relax class of the
//! surfaces' edges.

use mesh_algorithms::block as algo;
use mesh_core::geometry::Vec3;
use mesh_core::patch::PatchRole;
use serde_json::{Value, json};

use crate::{BlockError, TopologyFile, issues_error};

fn a3(p: Vec3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The check of a topology (`block.check`): counts, chains, faces, or every
/// issue found.
pub fn check(file: &TopologyFile) -> Result<Value, BlockError> {
    let t = file.topology()?;
    let c = algo::check(&t).map_err(issues_error)?;
    let mut out = json!({
        "blocks": t.blocks.len(),
        "cells": c.cells,
        "points": c.points,
        "shared_block_faces": c.block_faces_shared,
        "boundary_block_faces": c.boundary_faces,
        "chains": c.chains.iter().map(|ch| json!({
            "cells": ch.cells, "edges": ch.edges, "blocks": ch.blocks
        })).collect::<Vec<_>>(),
        "t_junctions": {
            "edges": t.junctions.len(),
            "coarse_faces": c.junctions.covers.iter().map(|cv| json!({
                "block": cv.block, "face": cv.corners, "sub_faces": cv.subs.len()
            })).collect::<Vec<_>>(),
        },
        "surface_edges": surface_edges_json(&t),
        "zones": zones_json(file),
    });
    // corners tied to the wall against their targets (BS-39): warnings
    if let Some(ties) = crate::wall::ties_json(file) {
        out["ties"] = ties;
    }
    Ok(out)
}

/// The domains of the blocks in their order, each with its blocks, its
/// cells and what the file says it is (MD-07).
pub fn zones_json(file: &TopologyFile) -> Value {
    let mut names: Vec<&str> = Vec::new();
    for b in &file.blocks {
        if !names.contains(&b.domain.as_str()) {
            names.push(&b.domain);
        }
    }
    names
        .into_iter()
        .map(|name| {
            let blocks: Vec<usize> = (0..file.blocks.len())
                .filter(|&b| file.blocks[b].domain == name)
                .collect();
            let cells: usize = blocks
                .iter()
                .map(|&b| file.blocks[b].cells.iter().product::<usize>())
                .sum();
            let tag = file.zones.iter().find(|z| z.name == name);
            json!({"name": name, "kind": tag.map(|z| z.kind),
                   "material": tag.and_then(|z| z.material.as_ref()),
                   "cells": cells, "blocks": blocks})
        })
        .collect()
}

/// The keep-or-relax class of every edge of the STL and STEP surfaces
/// (virtual topology, B2 step 3), with the reason, and a warning for each
/// kept edge that block edges do not run along.
pub fn surface_edges_json(t: &mesh_core::block::BlockTopology) -> Value {
    let mut out = Vec::new();
    for s in algo::edges::report(t) {
        let what = if s.step { "edge" } else { "crease" };
        let mut warnings = Vec::new();
        let edges: Vec<Value> = s
            .edges
            .iter()
            .map(|e| {
                let kept = e.class == algo::edges::EdgeClass::Keep;
                let followed = kept.then(|| s.followed.get(&e.id).copied().unwrap_or(0.0));
                if let Some(share) = followed.filter(|x| *x < 0.99) {
                    warnings.push(format!(
                        "{what} {} is kept, but block edges run along only {:.0}% of it: \
                         the grid cannot stay on the rest; put block edges along it or \
                         relax it (block.set_edges)",
                        e.id,
                        100.0 * share
                    ));
                }
                let mut v = json!({
                    "id": e.id,
                    "class": e.class.word(),
                    "set_by": if e.by_engineer { "engineer" } else { "auto" },
                    "auto": e.auto.word(),
                    "reason": e.reason,
                    "angle_deg": e.angle_deg,
                    "length": e.length,
                    "at": a3(e.mid),
                });
                if let Some(f) = e.faces {
                    v["faces"] = json!(f);
                }
                if let Some(h) = e.cell {
                    v["cell"] = json!(h);
                }
                if let Some(share) = followed {
                    v["followed_by_block_edges"] = json!(share);
                }
                v
            })
            .collect();
        let count = |c: algo::edges::EdgeClass| s.edges.iter().filter(|e| e.class == c).count();
        out.push(json!({
            "surface": s.name,
            "kind": if s.step { "step" } else { "stl" },
            "ids_are": if s.step { "STEP edge numbers" } else { "crease numbers of the STL" },
            "kept": count(algo::edges::EdgeClass::Keep),
            "relaxed": count(algo::edges::EdgeClass::Relax),
            "set_by_engineer": s.edges.iter().filter(|e| e.by_engineer).count(),
            "warnings": warnings,
            "edges": edges,
        }));
    }
    Value::Array(out)
}

/// The cell count of a topology, for the estimate (AG-15).
pub fn cell_count(file: &TopologyFile) -> Result<usize, BlockError> {
    let t = file.topology()?;
    algo::check(&t).map(|c| c.cells).map_err(issues_error)
}

/// The patches with the role `wall` (given, or from the name).
pub fn wall_patches(file: &TopologyFile) -> Vec<usize> {
    role_patches(file, PatchRole::Wall)
}

/// Whether the topology has a patch with the role wall (given, or from the
/// name): the elliptic grid keeps the wall spacing and slides the wall
/// nodes only there.
pub fn has_wall(file: &TopologyFile) -> bool {
    !wall_patches(file).is_empty()
}

/// The patches with a role (given, or from the name).
pub fn role_patches(file: &TopologyFile, role: PatchRole) -> Vec<usize> {
    file.patches
        .iter()
        .enumerate()
        .filter(|(_, p)| p.role.unwrap_or_else(|| PatchRole::from_name(&p.name)) == role)
        .map(|(i, _)| i)
        .collect()
}
