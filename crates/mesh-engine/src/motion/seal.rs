//! Valves that close (format 0.4 of `docs/motion-bundle.md`, section 6a):
//! the cut of an epoch mesh along a seat line, the connected regions of a
//! mesh, and the rules the seals and regions of an index follow.
//!
//! A closed valve rests at its smallest lift. The cells of the last gap
//! stay in the mesh, and the faces between them on the seat line are cut:
//! every such face becomes two wall faces, one on each side, and the nodes
//! on the line are doubled. No face joins the two sides any more, so
//! nothing can flow from one to the other, and every cell is the same cell
//! as before the cut, so the event that closes or opens the valve moves no
//! gas.

use std::collections::BTreeMap;

use mesh_io::handoff::{HandoffMesh, Patch, PatchRole};

use super::{BundleIndex, Epoch, Event};

fn find(root: &mut [usize], mut i: usize) -> usize {
    while root[i] != i {
        root[i] = root[root[i]];
        i = root[i];
    }
    i
}

fn join(root: &mut [usize], a: usize, b: usize) {
    let (a, b) = (find(root, a), find(root, b));
    // the smaller number stays the root
    root[a.max(b)] = a.min(b);
}

/// The connected region of every cell (cells joined by interior faces),
/// numbered in the order of the first cell.
pub(crate) fn regions(mesh: &HandoffMesh) -> Vec<usize> {
    let mut root: Vec<usize> = (0..mesh.cell_count()).collect();
    for (&a, &b) in mesh.owner.iter().zip(&mesh.neighbour) {
        join(&mut root, a, b);
    }
    let mut number: BTreeMap<usize, usize> = BTreeMap::new();
    (0..root.len())
        .map(|c| {
            let r = find(&mut root, c);
            let next = number.len();
            *number.entry(r).or_insert(next)
        })
        .collect()
}

/// `mesh` with some of its interior faces cut. `side` gets the owner and
/// the neighbour of an interior face and says whether the face is cut and
/// then on which side of the seal its owner is (0 or 1). The two sides are
/// the new last patches, walls with the names `names`. A node of a cut
/// face is doubled where the cut parts the cells around it; at the rim of a
/// cut that ends inside the mesh it stays one node.
///
/// Returns the mesh and for every point the point of `mesh` it came from:
/// the first `mesh.points.len()` points are the old ones in their order.
/// Cells keep their numbers.
pub(crate) fn cut(
    mesh: &HandoffMesh,
    side: &dyn Fn(usize, usize) -> Option<usize>,
    names: [&str; 2],
) -> Result<(HandoffMesh, Vec<usize>), String> {
    let interior = mesh.neighbour.len();
    let cuts: Vec<Option<usize>> = (0..interior)
        .map(|f| side(mesh.owner[f], mesh.neighbour[f]))
        .collect();
    if cuts.iter().all(Option::is_none) {
        return Err("the seat line cuts no face of the mesh".into());
    }

    // the faces around every node of the cut
    let mut around: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for f in (0..interior).filter(|&f| cuts[f].is_some()) {
        for &v in mesh.face(f) {
            around.entry(v).or_default();
        }
    }
    for f in 0..mesh.face_count() {
        for v in mesh.face(f) {
            if let Some(list) = around.get_mut(v) {
                list.push(f);
            }
        }
    }

    // the cells around a node, parted by the cut: the part of the first
    // cell keeps the node, every other part gets a copy
    let mut points = mesh.points.clone();
    let mut origin: Vec<usize> = (0..points.len()).collect();
    let mut copy: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for (&node, faces) in &around {
        let mut cells: Vec<usize> = faces
            .iter()
            .flat_map(|&f| [Some(mesh.owner[f]), mesh.neighbour.get(f).copied()])
            .flatten()
            .collect();
        cells.sort_unstable();
        cells.dedup();
        let at = |c: usize| cells.binary_search(&c).unwrap_or(0);
        let mut root: Vec<usize> = (0..cells.len()).collect();
        for &f in faces {
            if let (Some(&n), Some(None)) = (mesh.neighbour.get(f), cuts.get(f)) {
                join(&mut root, at(mesh.owner[f]), at(n));
            }
        }
        let mut of_part: BTreeMap<usize, usize> = BTreeMap::from([(0, node)]);
        for (i, &c) in cells.iter().enumerate() {
            let part = find(&mut root, i);
            let here = *of_part.entry(part).or_insert_with(|| {
                points.push(mesh.points[node]);
                origin.push(node);
                points.len() - 1
            });
            copy.insert((node, c), here);
        }
    }
    let node_of = |v: usize, cell: usize| copy.get(&(v, cell)).copied().unwrap_or(v);

    let mut offsets = vec![0];
    let mut nodes = Vec::new();
    let mut owner = Vec::with_capacity(mesh.owner.len());
    let mut neighbour = Vec::with_capacity(interior);
    let mut boundary_patch = Vec::new();
    let mut push = |ring: &mut dyn Iterator<Item = usize>, cell: usize| {
        nodes.extend(ring.map(|v| node_of(v, cell)));
        offsets.push(nodes.len());
        owner.push(cell);
    };
    for f in (0..interior).filter(|&f| cuts[f].is_none()) {
        push(&mut mesh.face(f).iter().copied(), mesh.owner[f]);
        neighbour.push(mesh.neighbour[f]);
    }
    for p in 0..mesh.patches.len() {
        for f in mesh.patch_faces(p) {
            push(&mut mesh.face(f).iter().copied(), mesh.owner[f]);
            boundary_patch.push(p);
        }
    }
    for s in 0..2 {
        for (f, owner_side) in cuts.iter().enumerate() {
            let Some(owner_side) = *owner_side else {
                continue;
            };
            // wound out of its cell: as stored for the owner, reversed for
            // the neighbour
            if owner_side == s {
                push(&mut mesh.face(f).iter().copied(), mesh.owner[f]);
            } else {
                push(&mut mesh.face(f).iter().rev().copied(), mesh.neighbour[f]);
            }
            boundary_patch.push(mesh.patches.len() + s);
        }
    }
    let mut patches = mesh.patches.clone();
    for name in names {
        if patches.iter().any(|p| p.name == name) {
            return Err(format!("the mesh already has a patch {name}"));
        }
        patches.push(Patch {
            source_name: None,
            role: PatchRole::Wall,
            name: name.to_string(),
        });
    }
    let mut new = HandoffMesh::from_faces(
        points,
        offsets,
        nodes,
        owner,
        neighbour,
        boundary_patch,
        mesh.cell_zone.clone(),
        mesh.zones.clone(),
        patches,
    )
    .map_err(|e| e.to_string())?;
    new.zone_tags.clone_from(&mesh.zone_tags);
    new.zone_cad_volumes.clone_from(&mesh.zone_cad_volumes);
    new.merged_faces = mesh.merged_faces;
    Ok((new, origin))
}

/// Values per old point carried to the points of a cut mesh.
pub(crate) fn carry(values: &[f64], origin: &[usize]) -> Vec<f64> {
    origin.iter().map(|&i| values[i]).collect()
}

fn doubled(names: &[String]) -> Option<&String> {
    names
        .iter()
        .enumerate()
        .find(|(i, n)| names[..*i].contains(n))
        .map(|(_, n)| n)
}

/// The names in `a` that are not in `b`.
fn without(a: &[String], b: &[String]) -> Vec<String> {
    a.iter().filter(|n| !b.contains(n)).cloned().collect()
}

/// The seals an event from `from` to `to` closes and opens.
pub(crate) fn changes(from: &Epoch, to: &Epoch) -> (Vec<String>, Vec<String>) {
    (
        without(&to.closed_seals, &from.closed_seals),
        without(&from.closed_seals, &to.closed_seals),
    )
}

fn event_uses(e: &Event) -> bool {
    !(e.seals_opened.is_empty()
        && e.seals_closed.is_empty()
        && e.regions_joined.is_empty()
        && e.regions_split.is_empty())
}

/// What makes the seals and regions of an index unreadable, as a sentence,
/// or `None`. `known` says whether the format version of the bundle has
/// them (0.4 on).
pub(crate) fn index_problem(index: &BundleIndex, known: bool) -> Option<String> {
    let used = !index.seals.is_empty()
        || !index.regions.is_empty()
        || index.epochs.iter().any(|e| !e.closed_seals.is_empty())
        || index.events.iter().any(event_uses);
    if used && !known {
        return Some(format!(
            "the bundle holds seals or regions, which belong to format 0.4; it says {}",
            index.format_version
        ));
    }
    let names: Vec<String> = index.seals.iter().map(|s| s.name.clone()).collect();
    if let Some(n) = doubled(&names) {
        return Some(format!("the name {n:?} is taken by two seals"));
    }
    let listed = |p: &String| {
        index
            .bodies
            .iter()
            .any(|b| b.patches.contains(p) || b.sliding_patches.contains(p))
            || index.sliding_patches.contains(p)
            || index.fixed_patches.contains(p)
    };
    let sealing: Vec<String> = index
        .seals
        .iter()
        .flat_map(|s| s.patches.iter().cloned())
        .collect();
    if let Some(p) = doubled(&sealing).or_else(|| sealing.iter().find(|p| listed(p))) {
        return Some(format!(
            "the patch {p} of a seal is in another list or in another seal as well"
        ));
    }
    for s in &index.seals {
        if s.name.is_empty() || s.patches.is_empty() {
            return Some(format!("the seal {:?} has no name or no patches", s.name));
        }
        if let Some(b) = &s.body
            && !index.bodies.iter().any(|o| o.name == *b)
        {
            return Some(format!(
                "the seal {} belongs to {b:?}, which is no body",
                s.name
            ));
        }
    }
    let regions: Vec<String> = index.regions.iter().map(|r| r.name.clone()).collect();
    if let Some(n) = doubled(&regions).or_else(|| regions.iter().find(|n| n.is_empty())) {
        return Some(format!("the name {n:?} is no name of one region"));
    }
    if let Some(r) = index.regions.iter().find(|r| !listed(&r.patch)) {
        return Some(format!(
            "the region {} is named by {}, which is in none of the four patch lists",
            r.name, r.patch
        ));
    }
    for (k, e) in index.epochs.iter().enumerate() {
        if let Some(n) =
            doubled(&e.closed_seals).or_else(|| e.closed_seals.iter().find(|n| !names.contains(n)))
        {
            return Some(format!(
                "closed_seals of epoch {k} names {n:?} twice, or it is no seal"
            ));
        }
    }
    for (k, e) in index.events.iter().enumerate() {
        let (Some(from), Some(to)) = (index.epochs.get(e.from), index.epochs.get(e.to)) else {
            continue;
        };
        let (closed, opened) = changes(from, to);
        let same = |a: &[String], b: &[String]| {
            a.len() == b.len() && doubled(a).is_none() && a.iter().all(|n| b.contains(n))
        };
        if !same(&e.seals_closed, &closed) || !same(&e.seals_opened, &opened) {
            return Some(format!(
                "event {k} closes {:?} and opens {:?}, but the closed_seals of its two epochs say {closed:?} and {opened:?}",
                e.seals_closed, e.seals_opened
            ));
        }
        for (pairs, seals) in [
            (&e.regions_split, &e.seals_closed),
            (&e.regions_joined, &e.seals_opened),
        ] {
            if let Some([a, b]) = pairs
                .iter()
                .find(|[a, b]| a == b || !regions.contains(a) || !regions.contains(b))
            {
                return Some(format!(
                    "event {k} names the pair {a:?}, {b:?}, which are not two regions of the bundle"
                ));
            }
            if !pairs.is_empty() && seals.is_empty() {
                return Some(format!(
                    "event {k} parts or joins regions without a seal that changes"
                ));
            }
        }
    }
    None
}

/// For every region of the index the connected region of the epoch mesh
/// its patch lies in, or what is wrong.
pub(crate) fn named_regions(
    mesh: &HandoffMesh,
    index: &BundleIndex,
) -> Result<BTreeMap<String, usize>, String> {
    let of_cell = regions(mesh);
    index
        .regions
        .iter()
        .map(|r| {
            let p = mesh
                .patches
                .iter()
                .position(|p| p.name == r.patch)
                .ok_or_else(|| {
                    format!(
                        "the region {} needs the patch {}, which the mesh does not have",
                        r.name, r.patch
                    )
                })?;
            let mut parts: Vec<usize> = mesh
                .patch_faces(p)
                .map(|f| of_cell[mesh.owner[f]])
                .collect();
            parts.sort_unstable();
            parts.dedup();
            match parts[..] {
                [one] => Ok((r.name.clone(), one)),
                _ => Err(format!(
                    "the patch {} of the region {} touches {} separate parts of the mesh, not one",
                    r.patch,
                    r.name,
                    parts.len()
                )),
            }
        })
        .collect()
}

/// What the regions an event names are not, on the meshes of its two
/// epochs.
pub(crate) fn event_problems(
    event: &Event,
    from: &BTreeMap<String, usize>,
    to: &BTreeMap<String, usize>,
) -> Vec<String> {
    let mut problems = Vec::new();
    for (pairs, one, two, what) in [
        (&event.regions_split, from, to, "splits"),
        (&event.regions_joined, to, from, "joins"),
    ] {
        for [a, b] in pairs {
            if one.get(a) != one.get(b) || two.get(a) == two.get(b) {
                problems.push(format!(
                    "event {} {what} the regions {a} and {b}, but on its two meshes they are not one region on one side of the event and two on the other",
                    event.index
                ));
            }
        }
    }
    problems
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_core::geometry::Vec3;
    use mesh_io::handoff::{CellFaces, patches_from_names};

    /// Four unit cubes in a square (2 x 2 x 1), cell i + 2 j.
    fn four_cubes() -> HandoffMesh {
        let at = |i: usize, j: usize, k: usize| i + 3 * (j + 3 * k);
        let mut points = Vec::new();
        for k in 0..2 {
            for j in 0..3 {
                for i in 0..3 {
                    points.push(Vec3::new(i as f64, j as f64, k as f64));
                }
            }
        }
        let mut cells = Vec::new();
        let mut boundary = Vec::new();
        for j in 0..2 {
            for i in 0..2 {
                let v = |a: usize, b: usize, c: usize| at(i + a, j + b, c);
                let faces = vec![
                    vec![v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(0, 1, 0)],
                    vec![v(1, 0, 0), v(1, 1, 0), v(1, 1, 1), v(1, 0, 1)],
                    vec![v(0, 0, 0), v(1, 0, 0), v(1, 0, 1), v(0, 0, 1)],
                    vec![v(0, 1, 0), v(0, 1, 1), v(1, 1, 1), v(1, 1, 0)],
                    vec![v(0, 0, 0), v(0, 1, 0), v(1, 1, 0), v(1, 0, 0)],
                    vec![v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)],
                ];
                for (f, outside) in [i == 0, i == 1, j == 0, j == 1, true, true]
                    .into_iter()
                    .enumerate()
                {
                    if outside {
                        boundary.push((faces[f].clone(), 0));
                    }
                }
                cells.push(CellFaces { faces, zone: 0 });
            }
        }
        HandoffMesh::from_cells(
            points,
            cells,
            vec!["fluid".into()],
            &boundary,
            patches_from_names(&["walls"]),
        )
        .unwrap()
    }

    /// Keep rule (SW-18). Invariant (MOT-25): a cut through a mesh parts it
    /// into two regions with every cell, its volume and its number as
    /// before, and the nodes on the cut are doubled; a cut that ends inside
    /// the mesh parts nothing, and the node line at its end stays one.
    /// Doubling every node of a cut face, or none, breaks it; the bundle
    /// tests only see cuts that go all the way through.
    #[test]
    fn a_cut_parts_the_cells_and_doubles_the_nodes_between_them() {
        let mesh = four_cubes();
        assert_eq!(regions(&mesh), [0, 0, 0, 0]);
        // all the way: between the cells of i = 0 and i = 1
        let all = |a: usize, b: usize| (a % 2 != b % 2).then_some(a % 2);
        let (parted, origin) = cut(&mesh, &all, ["low", "high"]).unwrap();
        assert_eq!(regions(&parted), [0, 1, 0, 1]);
        assert_eq!(parted.points.len(), mesh.points.len() + 6);
        assert_eq!(parted.cell_volumes(), mesh.cell_volumes());
        for (i, &o) in origin.iter().enumerate() {
            assert_eq!(parted.points[i], mesh.points[o]);
        }
        for (name, sign) in [("low", 1.0), ("high", -1.0)] {
            let p = parted.patches.iter().position(|p| p.name == name).unwrap();
            assert_eq!(parted.patch_faces(p).len(), 2);
            for f in parted.patch_faces(p) {
                let r: Vec<Vec3> = parted.face(f).iter().map(|&v| parted.points[v]).collect();
                assert_eq!((r[1] - r[0]).cross(r[2] - r[1]).x, sign, "{name}");
            }
        }
        // half way: only the face between the cells 0 and 1
        let half = |a: usize, b: usize| (a + b == 1).then_some(a);
        let (slit, _) = cut(&mesh, &half, ["low", "high"]).unwrap();
        assert_eq!(regions(&slit), [0, 0, 0, 0]);
        assert_eq!(slit.points.len(), mesh.points.len() + 2);
        // nothing to cut is an error, not a mesh with two empty patches
        assert!(cut(&mesh, &|_, _| None, ["low", "high"]).is_err());
    }
}
