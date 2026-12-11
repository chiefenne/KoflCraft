//! Two cells merged into one across a face that a finite-volume solver
//! takes as poor: where the owner-to-neighbour vector and the face normal
//! are more than a given angle apart (non-orthogonality), the face goes
//! and the two cells become one polyhedron. No point moves.
//!
//! Production meshers do the same in spirit: Fluent turns skewed cells
//! into polyhedra by merging the cells around one of their edges (Fluent
//! User's Guide, "Converting the Mesh to a Polyhedral Mesh"), and
//! Sorgente et al. (J. Comput. Phys. 521, 2025) merge polytopes by a
//! quality measure without moving a vertex, keeping only merges whose
//! cell stays a manifold. Here a merge is kept when the cell passes the
//! solver rules as exported (see [`super::verify::SolverRules`]), its
//! shell is a sphere, and the worst face around the two cells gets better;
//! the worst faces go first, and a merged cell can merge again up to
//! [`MAX_PARTS`] cells.
use super::verify::{self, ExportedCheck, MergedFace, Verdict};
use super::*;
use std::collections::{BinaryHeap, HashMap, HashSet};

/// The most cells one merged cell is made of: the merge removes a poor
/// face, it is not meant to coarsen the mesh.
pub const MAX_PARTS: usize = 4;

/// What [`merge_across`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MergeStats {
    /// Non-orthogonality above which two cells merge, degrees.
    pub above: f64,
    /// Interior faces above it, before and after.
    pub faces_above: [usize; 2],
    /// Largest non-orthogonality of an interior face, before and after,
    /// degrees.
    pub worst: [f64; 2],
    /// Merges kept.
    pub merged: usize,
    /// Cells the merges removed (a merge of n cells removes n - 1).
    pub removed: usize,
    /// Faces above the angle between two wall layer cells: left, so the
    /// layers stay whole.
    pub between_layer_cells: usize,
    /// Faces above the angle whose merge was not kept: the merged cell
    /// would fail the solver rules or not be a sphere, it would hold more
    /// than [`MAX_PARTS`] cells, or the faces around it would not get
    /// better.
    pub refused: usize,
    /// The worst faces left above the angle (at most [`LISTED`]): centre
    /// and degrees.
    pub left: Vec<([f64; 3], f64)>,
}

/// The most faces [`MergeStats::left`] lists.
pub const LISTED: usize = 20;

/// The outcome of one try.
enum Try {
    /// Kept; the faces of the merged cell still above the angle.
    Kept(Vec<(f64, usize, usize)>),
    Layers,
    Refused,
}

/// The cell `id` is made of: its faces as rings.
fn rings(cells: &[Cell], id: usize) -> Vec<Vec<usize>> {
    cells[id].element.faces()
}

fn key(ring: &[usize]) -> Vec<usize> {
    let mut k = ring.to_vec();
    k.sort_unstable();
    k
}

/// The exact volume of an element (a polyhedron's from its source parts).
fn exact_volume(p: &[Vec3], element: &Element) -> f64 {
    match element {
        Element::Polyhedron(poly) => poly.expected_volume,
        Element::Wedge(w) => verify::wedge(w.map(|i| p[i])).1,
        Element::Tet([o, a, b, c]) => {
            let [o, a, b, c] = [*o, *a, *b, *c].map(|i| p[i]);
            (b - a).cross(c - a).dot(a - o) / 6.0
        }
    }
}

/// The faces of two cells without the faces they share, when the two
/// share at least one face and the rest is a closed sphere: every edge used
/// twice, in opposite directions, and V - E + F = 2.
fn merged_faces(fa: &[Vec<usize>], fb: &[Vec<usize>]) -> Option<Vec<Vec<usize>>> {
    let ka: HashSet<Vec<usize>> = fa.iter().map(|r| key(r)).collect();
    let kb: HashSet<Vec<usize>> = fb.iter().map(|r| key(r)).collect();
    let shared: HashSet<&Vec<usize>> = ka.intersection(&kb).collect();
    if shared.is_empty() {
        return None;
    }
    let faces: Vec<Vec<usize>> = fa
        .iter()
        .chain(fb)
        .filter(|r| !shared.contains(&key(r)))
        .cloned()
        .collect();
    let mut edges: HashMap<(usize, usize), (u32, i32)> = HashMap::new();
    let mut nodes = HashSet::new();
    for ring in &faces {
        for (k, &a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            nodes.insert(a);
            let e = edges.entry((a.min(b), a.max(b))).or_default();
            e.0 += 1;
            e.1 += if a < b { 1 } else { -1 };
        }
    }
    let sphere =
        edges.values().all(|&u| u == (2, 0)) && nodes.len() + faces.len() == edges.len() + 2;
    sphere.then_some(faces)
}

/// Faces of cell `id` between a wall layer cell and a core cell, as the
/// final check counts them (the same ring in both cells, so not a welded
/// interface).
fn layer_core_faces(cells: &[Cell], check: &ExportedCheck, id: usize) -> usize {
    let core = cells[id].layer == 0;
    let canon = check.table().canon();
    rings(cells, id)
        .iter()
        .filter(|ring| {
            let mapped: Vec<usize> = match canon {
                Some(c) => ring.iter().map(|&v| c[v]).collect(),
                None => ring.to_vec(),
            };
            check
                .table()
                .other(&mapped, id)
                .filter(|&o| (cells[o].layer == 0) != core)
                .is_some_and(|o| {
                    let k = key(ring);
                    rings(cells, o).iter().any(|r| key(r) == k)
                })
        })
        .count()
}

/// The faces of `ids` (each cell with its verdict and faces, the cells
/// across at `centre`; a face between two of them once): the largest
/// non-orthogonality, the sum of the degrees above `above`, and whether a
/// face points back.
struct Local {
    worst: f64,
    excess: f64,
    turned: bool,
}

fn local(
    ids: &[usize],
    looked: &HashMap<usize, (Verdict, Vec<MergedFace>)>,
    centre: impl Fn(usize) -> Vec3,
    above: f64,
) -> Local {
    let mut out = Local {
        worst: 0.0,
        excess: 0.0,
        turned: false,
    };
    for &id in ids {
        let Some((own, faces)) = looked.get(&id) else {
            continue;
        };
        for &(across, area, c) in faces {
            let d = match across {
                // the face once, from the lower id of two looked-at cells
                Some(o) if o < id && looked.contains_key(&o) => continue,
                Some(o) => centre(o) - own.centre,
                None => c - own.centre,
            };
            let (degrees, back) = verify::non_orthogonality(d, area);
            out.worst = out.worst.max(degrees);
            out.excess += (degrees - above).max(0.0);
            out.turned |= back;
        }
    }
    out
}

struct Merger<'a> {
    p: &'a [Vec3],
    above: f64,
    centres: Vec<Vec3>,
    dead: Vec<bool>,
    parts: Vec<usize>,
    /// Boundary faces by owner.
    owned: HashMap<usize, Vec<usize>>,
    /// Change of the number of faces between layer and core cells.
    delta: isize,
    removed: usize,
}

impl Merger<'_> {
    fn owns_cap(&self, boundary: &[BoundaryFace], id: usize) -> bool {
        self.owned
            .get(&id)
            .into_iter()
            .flatten()
            .any(|&f| is_cap(boundary[f].patch))
    }

    /// Looks at the cells `ids` as exported now.
    fn look(
        &self,
        cells: &[Cell],
        check: &ExportedCheck,
        ids: &[usize],
    ) -> HashMap<usize, (Verdict, Vec<MergedFace>)> {
        ids.iter()
            .map(|&id| (id, check.exported_cell(self.p, cells, id)))
            .collect()
    }

    /// Whether cell `c` may join a merge into the cells of `group`.
    fn may_join(
        &self,
        cells: &[Cell],
        boundary: &[BoundaryFace],
        group: &[usize],
        c: usize,
    ) -> bool {
        !self.dead[c]
            && !group.contains(&c)
            && cells[c].region == cells[group[0]].region
            && group.iter().map(|&g| self.parts[g]).sum::<usize>() + self.parts[c] <= MAX_PARTS
            && !(cells[c].layer > 0 && self.owns_cap(boundary, c))
    }

    /// Merges `a` and `b`; where that fails because of one cell next to
    /// them (a neighbour whose faces to the merged cell do not make one
    /// clean face, or the cell across a face of the merged cell that its
    /// centre does not see), that cell joins and the merge is tried again,
    /// up to [`MAX_PARTS`] cells (as Fluent merges all the cells around an
    /// edge).
    fn try_merge(
        &mut self,
        cells: &mut [Cell],
        boundary: &mut [BoundaryFace],
        check: &mut ExportedCheck,
        a: usize,
        b: usize,
    ) -> Try {
        if cells[a].layer > 0 && cells[b].layer > 0 {
            return Try::Layers;
        }
        let first = (cells[a].layer > 0 && self.owns_cap(boundary, a))
            || !self.may_join(cells, boundary, &[a], b);
        if first {
            if crate::trace_enabled() {
                eprintln!("kofl trace: merge {a}+{b} refused: region, size or port layer");
            }
            return Try::Refused;
        }
        let mut group = vec![a, b];
        loop {
            match self.try_group(cells, boundary, check, &group) {
                Ok(still) => return Try::Kept(still),
                Err(Some(c)) if self.may_join(cells, boundary, &group, c) => group.push(c),
                Err(_) => return Try::Refused,
            }
        }
    }

    /// One try to merge the cells of `group` into its first: the faces
    /// still above the angle when kept, else the cell that would help if
    /// it joined, if any.
    fn try_group(
        &mut self,
        cells: &mut [Cell],
        boundary: &mut [BoundaryFace],
        check: &mut ExportedCheck,
        group: &[usize],
    ) -> Result<Vec<(f64, usize, usize)>, Option<usize>> {
        let a = group[0];
        let mut faces = rings(cells, a);
        for &g in &group[1..] {
            faces = match merged_faces(&faces, &rings(cells, g)) {
                Some(f) => f,
                None => {
                    if crate::trace_enabled() {
                        eprintln!("kofl trace: merge {group:?} refused: not one sphere");
                    }
                    return Err(None);
                }
            };
        }
        // the faces around the cells before
        let mut around: Vec<usize> = group
            .iter()
            .flat_map(|&g| check.neighbours_of(cells, g))
            .filter(|n| !group.contains(n))
            .collect();
        around.sort_unstable();
        around.dedup();
        let mut before_ids = group.to_vec();
        before_ids.extend(&around);
        let looked = self.look(cells, check, &before_ids);
        let before = local(&before_ids, &looked, |o| self.centres[o], self.above);
        // faces between a layer cell and a core cell: each one inside the
        // group is counted by both of its cells
        let mut inside = 0;
        for (i, &x) in group.iter().enumerate() {
            for &y in &group[i + 1..] {
                if (cells[x].layer == 0) != (cells[y].layer == 0) {
                    let ky: HashSet<Vec<usize>> = rings(cells, y).iter().map(|r| key(r)).collect();
                    inside += rings(cells, x)
                        .iter()
                        .filter(|r| ky.contains(&key(r)))
                        .count();
                }
            }
        }
        let layer_core_before = group
            .iter()
            .map(|&g| layer_core_faces(cells, check, g))
            .sum::<usize>()
            - inside;
        // the merged cell in place of `a`; the others leave the face table
        let volume: f64 = group
            .iter()
            .map(|&g| exact_volume(self.p, &cells[g].element))
            .sum();
        let poly = Polyhedron::new(faces, self.centres[a], None, volume);
        let merged = Cell {
            element: Element::Polyhedron(Box::new(poly)),
            layer: 0,
            region: cells[a].region,
        };
        for &g in group {
            check.remove(g, &cells[g].element);
        }
        let old = std::mem::replace(&mut cells[a], merged);
        check.insert(a, &cells[a].element);
        let mut after_ids = vec![a];
        after_ids.extend(check.neighbours_of(cells, a));
        let looked = self.look(cells, check, &after_ids);
        let fresh = |o: usize| looked.get(&o).map_or(self.centres[o], |(v, _)| v.centre);
        let after = local(&after_ids, &looked, fresh, self.above);
        // better: less above the angle in all, and no face worse than the
        // worst before
        let better = after.excess < before.excess && after.worst <= before.worst;
        let failing = after_ids
            .iter()
            .find_map(|&id| looked[&id].0.failure().map(|f| (id, f)));
        if failing.is_some() || after.turned || !better {
            let (own, own_faces) = &looked[&a];
            // the cell that would help: a failing neighbour, else the cell
            // across a face the merged centre does not see, else the cell
            // across the worst face of the merged cell
            let unseen = own_faces
                .iter()
                .find(|&&(across, area, c)| across.is_some() && area.dot(c - own.centre) <= 0.0)
                .and_then(|f| f.0);
            let worst = own_faces
                .iter()
                .filter_map(|&(across, area, _)| {
                    let o = across?;
                    Some((verify::non_orthogonality(fresh(o) - own.centre, area).0, o))
                })
                .max_by(|x, y| x.0.total_cmp(&y.0))
                .filter(|w| w.0 > self.above)
                .map(|w| w.1);
            let helper = match failing {
                Some((id, _)) if id != a => Some(id),
                Some(_) => unseen,
                None => worst,
            };
            if crate::trace_enabled() {
                eprintln!(
                    "kofl trace: merge {group:?} refused: {}, worst {:.2} -> {:.2}, excess {:.2} -> {:.2}, next {helper:?}",
                    match failing {
                        Some((id, f)) if id == a => format!("merged cell fails: {f}"),
                        Some((_, f)) => format!("neighbour fails: {f}"),
                        None if after.turned => "a face turns away".to_string(),
                        None => "not better".to_string(),
                    },
                    before.worst,
                    after.worst,
                    before.excess,
                    after.excess
                );
            }
            check.remove(a, &cells[a].element);
            cells[a] = old;
            for &g in group {
                check.insert(g, &cells[g].element);
            }
            return Err(helper);
        }
        // kept: the kernel point is the solver's centre (every face pyramid
        // on it is positive)
        let centre = looked[&a].0.centre;
        if let Element::Polyhedron(poly) = &mut cells[a].element {
            poly.interior = centre;
        }
        for (&id, (v, _)) in &looked {
            self.centres[id] = v.centre;
        }
        self.removed += group.len() - 1;
        for &g in &group[1..] {
            self.dead[g] = true;
            self.parts[a] += self.parts[g];
            if let Some(moved) = self.owned.remove(&g) {
                for &f in &moved {
                    boundary[f].owner = a;
                }
                self.owned.entry(a).or_default().extend(moved);
            }
        }
        self.delta += layer_core_faces(cells, check, a) as isize - layer_core_before as isize;
        Ok(looked[&a]
            .1
            .iter()
            .filter_map(|&(across, area, _)| {
                let o = across?;
                let (degrees, _) = verify::non_orthogonality(self.centres[o] - centre, area);
                (degrees > self.above).then_some((degrees, a, o))
            })
            .collect())
    }
}

/// Merges the two cells of every interior face above `above` degrees of
/// non-orthogonality where that makes the faces around them better (see
/// the module notes), worst face first. Removes the merged cells and gives
/// their boundary faces to the cell they went into. Returns the counts and
/// the change of the number of faces between layer and core cells (the
/// final check expects it).
pub(super) fn merge_across(
    p: &[Vec3],
    cells: &mut Vec<Cell>,
    boundary: &mut [BoundaryFace],
    check: &mut ExportedCheck,
    above: f64,
) -> Result<(MergeStats, isize), String> {
    if !(above.is_finite() && above > 0.0 && above < 90.0) {
        return Err(format!(
            "merge angle {above} must lie between 0 and 90 degrees"
        ));
    }
    let scan = verify::scan_faces(p, cells, check.table(), above)?;
    let mut stats = MergeStats {
        above,
        faces_above: [scan.above.len(), 0],
        worst: [scan.worst, 0.0],
        ..MergeStats::default()
    };
    let mut owned: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, f) in boundary.iter().enumerate() {
        owned.entry(f.owner).or_default().push(i);
    }
    let mut merger = Merger {
        p,
        above,
        centres: scan.centres,
        dead: vec![false; cells.len()],
        parts: vec![1; cells.len()],
        owned,
        delta: 0,
        removed: 0,
    };
    // angles in [0, 180] order as their bits
    let mut queue: BinaryHeap<(u64, usize, usize)> = scan
        .above
        .iter()
        .map(|&(d, a, b, _)| (d.to_bits(), a, b))
        .collect();
    let mut tried: HashSet<(usize, usize)> = HashSet::new();
    while let Some((_, a, b)) = queue.pop() {
        if merger.dead[a] || merger.dead[b] || !tried.insert((a.min(b), a.max(b))) {
            continue;
        }
        match merger.try_merge(cells, boundary, check, a, b) {
            Try::Kept(still) => {
                stats.merged += 1;
                for (d, x, y) in still {
                    tried.remove(&(x.min(y), x.max(y)));
                    queue.push((d.to_bits(), x, y));
                }
            }
            Try::Layers => stats.between_layer_cells += 1,
            Try::Refused => stats.refused += 1,
        }
    }
    // drop the merged-away cells
    let mut new_id = vec![usize::MAX; cells.len()];
    let mut next = 0;
    for (id, &dead) in merger.dead.iter().enumerate() {
        if !dead {
            new_id[id] = next;
            next += 1;
        }
    }
    let mut id = 0;
    cells.retain(|_| {
        let keep = !merger.dead[id];
        id += 1;
        keep
    });
    for f in boundary.iter_mut() {
        f.owner = new_id[f.owner];
        if f.owner == usize::MAX {
            return Err("a boundary face lost its cell in a merge".into());
        }
    }
    let table = verify::FaceTable::new_mapped(cells, check.table().canon().map(<[usize]>::to_vec))?;
    let after = verify::scan_faces(p, cells, &table, above)?;
    stats.removed = merger.removed;
    stats.faces_above[1] = after.above.len();
    stats.worst[1] = after.worst;
    stats.left = after
        .above
        .iter()
        .take(LISTED)
        .map(|&(d, _, _, c)| ([c.x, c.y, c.z], d))
        .collect();
    if crate::trace_enabled() {
        for &(d, a, b, c) in &after.above {
            eprintln!(
                "kofl trace: left above {above}°: {d:.2}° at ({:.3}, {:.3}, {:.3}), cells {a} {b} (layers {} {})",
                c.x, c.y, c.z, cells[a].layer, cells[b].layer
            );
        }
    }
    Ok((stats, merger.delta))
}

#[cfg(test)]
mod tests {
    use super::merged_faces;

    /// The six outward faces of the unit cube at column `i`, row `j` of a
    /// 4 x 4 x 2 lattice of nodes (node `16 k + 4 j + i`).
    fn cube(i: usize, j: usize) -> Vec<Vec<usize>> {
        let n = |di: usize, dj: usize, k: usize| 16 * k + 4 * (j + dj) + i + di;
        let [a, b, c, d] = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(x, y)| n(x, y, 0));
        let [e, f, g, h] = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(x, y)| n(x, y, 1));
        vec![
            vec![a, d, c, b],
            vec![e, f, g, h],
            vec![a, b, f, e],
            vec![b, c, g, f],
            vec![c, d, h, g],
            vec![d, a, e, h],
        ]
    }

    /// Keep rule (SW-18). Invariant: two cells merge into one closed
    /// sphere without the faces they shared, and only then: two cubes
    /// that share a face give a box of ten faces, two cubes that share no
    /// face give nothing, and seven cubes of a ring of eight merge one by
    /// one, but the eighth, which shares a face with both ends, would close
    /// the ring into a torus and gives nothing. Breaks when the shared face
    /// stays inside the merged cell or a merge makes a cell with a hole,
    /// which the solver rules do not see (every edge is still used twice
    /// and in opposite directions). No other test builds such cells.
    #[test]
    fn two_cells_merge_into_one_sphere_without_their_shared_face() {
        let merged = merged_faces(&cube(0, 0), &cube(1, 0)).unwrap();
        assert_eq!(merged.len(), 10);
        assert!(!merged.iter().any(|f| {
            let mut k = f.clone();
            k.sort_unstable();
            k == vec![1, 5, 17, 21]
        }));
        assert!(merged_faces(&cube(0, 0), &cube(2, 2)).is_none());
        let ring = [
            (0, 0),
            (1, 0),
            (2, 0),
            (2, 1),
            (2, 2),
            (1, 2),
            (0, 2),
            (0, 1),
        ];
        let mut cell = cube(0, 0);
        for &(i, j) in &ring[1..7] {
            cell = merged_faces(&cell, &cube(i, j)).unwrap();
        }
        assert!(merged_faces(&cell, &cube(0, 1)).is_none());
    }
}
