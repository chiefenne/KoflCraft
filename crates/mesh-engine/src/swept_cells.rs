//! The swept solids of an assembly in the volume mesh (MD-24): their
//! faces are looked up in the tetrahedral scaffold, their tetrahedra are
//! taken out before the polyhedral cells are made, and their prism
//! columns ([`mesh_algorithms::duct::swept`]) are added to the finished
//! mesh, where the weld of the contacts joins them to their neighbours.
use std::cell::RefCell;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap, HashSet};

use mesh_algorithms::duct::swept::{Beside, Corners, Piece, StripQuad, SweptSolid};
use mesh_algorithms::duct::{self, DuctMesh, Scaffold};
use mesh_algorithms::scaffold::{Mirror, Mirrored};
use mesh_core::geometry::Vec3;

/// What a surface triangle of a swept solid lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum On {
    /// The outer boundary, with its patch tag.
    Hull(usize),
    /// The inner surface `k` (a pair of regions); 0: the solid is the
    /// region the surface's normal points into, 1: the one behind it.
    Side(usize, usize),
}

/// One swept solid as the scaffold has it, in scaffold vertices before
/// the crack.
pub(crate) struct Planned {
    pub region: usize,
    pub start: Vec<([usize; 3], On)>,
    pub far: Vec<On>,
    pub columns: BTreeMap<usize, Vec<usize>>,
    pub layers: usize,
    pub strips: Vec<(StripQuad, On)>,
}

/// The swept solids of one build.
#[derive(Default)]
pub(crate) struct Plan {
    /// The scaffold's points before the crack.
    pub points: Vec<Vec3>,
    pub solids: Vec<Planned>,
    /// The moves of the wall corners ([`duct::WallLift`]), by the same
    /// vertices.
    pub edges: HashMap<[usize; 2], Vec3>,
    pub faces: HashMap<[usize; 3], Vec3>,
    /// The contacts between two swept solids: neither side has cells of
    /// the scaffold, so both take the corners as the moves give them.
    pub between: HashSet<usize>,
}

fn sorted3(mut t: [usize; 3]) -> [usize; 3] {
    t.sort_unstable();
    t
}

fn sorted2(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

/// A surface triangle of the scaffold as the swept solid `region` sees
/// it: wound out of the solid, and what it lies on.
fn seen(
    scaffold: &Scaffold,
    pairs: &[(usize, usize)],
    region: usize,
    hull: &HashMap<[usize; 3], usize>,
    shell: &HashMap<[usize; 3], usize>,
    t: [usize; 3],
) -> Result<([usize; 3], On), String> {
    let key = sorted3(t);
    if let Some(&i) = hull.get(&key) {
        let (tri, tag) = scaffold.boundary[i];
        return Ok((tri, On::Hull(tag)));
    }
    let Some(&i) = shell.get(&key) else {
        return Err("the tetrahedral scaffold changed a triangle of its faces".into());
    };
    let (tri, k) = scaffold.shells[i];
    // the normal of an inner triangle points into the second region of
    // its pair
    match pairs.get(k) {
        Some(&(_, into)) if into == region => Ok(([tri[0], tri[2], tri[1]], On::Side(k, 0))),
        Some(&(behind, _)) if behind == region => Ok((tri, On::Side(k, 1))),
        _ => Err("a face of the solid lies between two other regions".into()),
    }
}

/// Look up the swept solids in the scaffold as it was built (before the
/// regions are labelled): `swept[i]` is a solid's region and its sweep as
/// the scaffold kept it ([`mesh_algorithms::scaffold::build_with_mirrors`]),
/// or why it did not. Returns one entry per solid: its faces with what
/// each lies on, or why it cannot be built as a sweep.
pub(crate) fn plan(
    scaffold: &Scaffold,
    pairs: &[(usize, usize)],
    swept: &[(usize, &Mirrored)],
) -> Vec<Result<Planned, String>> {
    let hull: HashMap<[usize; 3], usize> = (scaffold.boundary.iter().enumerate())
        .map(|(i, (t, _))| (sorted3(*t), i))
        .collect();
    let shell: HashMap<[usize; 3], usize> = (scaffold.shells.iter().enumerate())
        .map(|(i, (t, _))| (sorted3(*t), i))
        .collect();
    let one = |region: usize, s: &Mirror| -> Result<Planned, String> {
        let see = |t: [usize; 3]| seen(scaffold, pairs, region, &hull, &shell, t);
        let far_of = |v: usize| -> Result<usize, String> {
            (s.far.get(&v).copied())
                .ok_or_else(|| "a point of the start end has no image".to_string())
        };
        let mut start = Vec::with_capacity(s.start.len());
        let mut far = Vec::with_capacity(s.start.len());
        let mut columns: BTreeMap<usize, Vec<usize>> = s.columns.clone();
        for t in &s.start {
            start.push(see(*t)?);
            far.push(see([far_of(t[0])?, far_of(t[1])?, far_of(t[2])?])?.1);
            for &v in t {
                if let Entry::Vacant(free) = columns.entry(v) {
                    free.insert(vec![v, far_of(v)?]);
                }
            }
        }
        let mut strips = Vec::with_capacity(s.rim.len() * s.layers);
        for &[a, b] in &s.rim {
            let (Some(ca), Some(cb)) = (s.columns.get(&a), s.columns.get(&b)) else {
                return Err("a point of the rim has no point per layer".into());
            };
            if ca.len() != s.layers + 1 || cb.len() != s.layers + 1 {
                return Err("a point of the rim has no point per layer".into());
            }
            for (k, (x, y)) in ca.windows(2).zip(cb.windows(2)).enumerate() {
                let q = [x[0], y[0], y[1], x[1]];
                // either diagonal, as the scaffold has it
                let ways = [
                    [[q[0], q[1], q[2]], [q[0], q[2], q[3]]],
                    [[q[0], q[1], q[3]], [q[1], q[2], q[3]]],
                ];
                let found = ways.iter().find_map(|w| {
                    let (t, on) = see(w[0]).ok()?;
                    let (u, on_u) = see(w[1]).ok()?;
                    (on == on_u).then_some(([t, u], on))
                });
                let Some((triangles, on)) = found else {
                    return Err(
                        "the tetrahedral scaffold changed a quadrilateral of its side faces".into(),
                    );
                };
                strips.push((
                    StripQuad {
                        edge: [a, b],
                        layer: k,
                        triangles,
                        patch: 0,
                    },
                    on,
                ));
            }
        }
        Ok(Planned {
            region,
            start,
            far,
            columns,
            layers: s.layers,
            strips,
        })
    };
    (swept.iter())
        .map(|&(region, s)| match s {
            Ok(s) => one(region, s),
            Err(why) => Err(why.clone()),
        })
        .collect()
}

/// Put the centres of the strip triangles of `solids` on the line between
/// the middles of the strip's lower and upper edge, as moves in the
/// scaffold's table of wall corners: the face between the two prism
/// columns at a rim edge runs along that line, and is flat when the
/// centres lie on it.
pub(crate) fn straighten_strips(scaffold: &mut Scaffold, solids: &[Planned]) {
    let p = &scaffold.points;
    let mut moves: Vec<([usize; 3], Vec3)> = Vec::new();
    for s in solids {
        for (q, _) in &s.strips {
            let (ca, cb) = (&s.columns[&q.edge[0]], &s.columns[&q.edge[1]]);
            let middle = |k: usize| {
                let e = sorted2(ca[k], cb[k]);
                let lift = scaffold.lift.edges.get(&e).copied().unwrap_or(Vec3::ZERO);
                (p[e[0]] + p[e[1]]) * 0.5 + lift
            };
            let (low, high) = (middle(q.layer), middle(q.layer + 1));
            for t in q.triangles {
                let on_low = t.contains(&ca[q.layer]) && t.contains(&cb[q.layer]);
                let share = if on_low { 1.0 / 3.0 } else { 2.0 / 3.0 };
                let centroid = (p[t[0]] + p[t[1]] + p[t[2]]) / 3.0;
                moves.push((sorted3(t), low + (high - low) * share - centroid));
            }
        }
    }
    for (key, d) in moves {
        scaffold.lift.faces.insert(key, d);
    }
}

/// Take the tetrahedra of the regions `swept` out of the cracked
/// scaffold, with their boundary faces and the points only they use.
/// `tet_region` is the region of every tetrahedron. The table of copies
/// then names the vertex before the crack of every point left, so the
/// moves of the wall corners are still found.
pub(crate) fn prune(scaffold: &mut Scaffold, tet_region: &[usize], swept: &HashSet<usize>) {
    if swept.is_empty() || tet_region.len() != scaffold.tetrahedra.len() {
        return;
    }
    let mut kept_faces: HashSet<[usize; 3]> = HashSet::new();
    let mut used = vec![false; scaffold.points.len()];
    let mut tetrahedra = Vec::with_capacity(scaffold.tetrahedra.len());
    for (tet, region) in scaffold.tetrahedra.iter().zip(tet_region) {
        if swept.contains(region) {
            continue;
        }
        for f in [
            [tet[0], tet[1], tet[2]],
            [tet[0], tet[1], tet[3]],
            [tet[0], tet[2], tet[3]],
            [tet[1], tet[2], tet[3]],
        ] {
            kept_faces.insert(sorted3(f));
        }
        for &v in tet {
            used[v] = true;
        }
        tetrahedra.push(*tet);
    }
    let mut new_id = vec![usize::MAX; used.len()];
    let mut points = Vec::with_capacity(used.len());
    let mut copies = HashMap::new();
    let mut layer_limit = Vec::new();
    for (v, &u) in used.iter().enumerate() {
        if !u {
            continue;
        }
        new_id[v] = points.len();
        copies.insert(
            points.len(),
            scaffold.lift.copies.get(&v).copied().unwrap_or(v),
        );
        if let Some(&l) = scaffold.layer_limit.get(v) {
            layer_limit.resize(points.len(), 1.0);
            layer_limit.push(l);
        }
        points.push(scaffold.points[v]);
    }
    scaffold
        .boundary
        .retain(|(t, _)| kept_faces.contains(&sorted3(*t)));
    for (t, _) in &mut scaffold.boundary {
        *t = t.map(|v| new_id[v]);
    }
    scaffold.tetrahedra = tetrahedra
        .into_iter()
        .map(|t| t.map(|v| new_id[v]))
        .collect();
    scaffold.twins.retain(|&(c, o)| used[c] && used[o]);
    for (c, o) in &mut scaffold.twins {
        (*c, *o) = (new_id[*c], new_id[*o]);
    }
    scaffold.points = points;
    scaffold.layer_limit = layer_limit;
    scaffold.lift.copies = copies;
}

/// The neighbours' sides of the contacts of the solids of `plan`: inner
/// surface and side (0 front, 1 back), each once. A cell of a neighbour
/// shares its faces there with one prism.
pub(crate) fn neighbour_sides(plan: &Plan) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = (plan.solids.iter())
        .flat_map(|s| {
            (s.start.iter().map(|(_, on)| *on))
                .chain(s.far.iter().copied())
                .chain(s.strips.iter().map(|(_, on)| *on))
        })
        .filter_map(|on| match on {
            On::Side(k, own) if !plan.between.contains(&k) => Some((k, 1 - own)),
            _ => None,
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// The cell on the other side of a face of a swept solid.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Across {
    /// A cell of the mesh as it is: of a meshed neighbour, or of a swept
    /// solid built before.
    Cell(usize),
    /// A cell of a swept solid that is built later: the solid, the start
    /// vertex of the column, the layer.
    Planned(usize, usize, usize),
    /// Some cell of a swept solid that is not built yet, behind the
    /// boundary faces of this patch.
    Side(usize),
}

/// What became of one swept solid in the finished mesh.
pub(crate) struct Built {
    pub region: usize,
    pub cells: usize,
    pub volume: f64,
    pub maximum_non_orthogonality: f64,
    /// Faces between two of its cells above 70 degrees.
    pub faces_above_70: usize,
    /// Corners of its faces that lie where the neighbour left them
    /// instead of where the table of moves put them.
    pub corners_left: usize,
    /// Columns cut into sectors, and the cells the solid has more for it.
    pub columns_cut: usize,
    pub cells_from_cuts: usize,
}

/// Build the prism columns of every solid of `plan` and add them to
/// `mesh`, whose boundary holds the neighbours' sides of the contacts:
/// `side(k, s)` is the patch id of side `s` of inner surface `k` (the
/// solid's own side, see [`On::Side`]) and `hull(tag)` that of a boundary
/// tag, `patches` the number of patch ids. A corner of a face (an edge middle, a triangle centre) is taken
/// where the table of moves puts it when the neighbour has a point there,
/// else at the plain middle.
pub(crate) fn append(
    mesh: &mut DuctMesh,
    plan: &Plan,
    patches: usize,
    side: &dyn Fn(usize, usize) -> usize,
    hull: &dyn Fn(usize) -> usize,
) -> Result<Vec<Built>, String> {
    let extent = (mesh.points.iter())
        .chain(&plan.points)
        .fold(0.0f64, |m, p| m.max(p.max_abs_component()))
        .max(1e-300);
    let h = 1e-9 * extent;
    let cell = |x: Vec3| {
        (
            (x.x / h).round() as i64,
            (x.y / h).round() as i64,
            (x.z / h).round() as i64,
        )
    };
    // the cell every swept solid has at each of its surface triangles
    // before any of its columns is cut: the layer of the cell (the solid
    // and its triangle by sorted vertices), and the start vertex of the
    // column of every surface point
    let mut planned: HashMap<[usize; 3], Vec<(usize, usize)>> = HashMap::new();
    let mut column_of: Vec<HashMap<usize, usize>> = Vec::with_capacity(plan.solids.len());
    for (index, s) in plan.solids.iter().enumerate() {
        let far_of = |v: usize| {
            s.columns
                .get(&v)
                .and_then(|c| c.last().copied())
                .unwrap_or(v)
        };
        for (t, _) in &s.start {
            planned.entry(sorted3(*t)).or_default().push((index, 0));
            (planned.entry(sorted3(t.map(far_of))).or_default())
                .push((index, s.layers.saturating_sub(1)));
        }
        for (q, _) in &s.strips {
            for t in q.triangles {
                planned
                    .entry(sorted3(t))
                    .or_default()
                    .push((index, q.layer));
            }
        }
        column_of.push(
            (s.columns.iter())
                .flat_map(|(&v, column)| column.iter().map(move |&p| (p, v)))
                .collect(),
        );
    }
    let names: RefCell<HashMap<Across, usize>> = RefCell::new(HashMap::new());
    let name = |a: Across| {
        let mut names = names.borrow_mut();
        let n = names.len();
        *names.entry(a).or_insert(n)
    };
    // the cells beside the swept solids as they were judged when they
    // were built: their faces on a solid joined per side
    let mut beside = Beside::new(&mesh.cells)?;
    let sides: HashSet<usize> = (plan.solids.iter())
        .flat_map(|s| {
            (s.start.iter().map(|(_, on)| *on))
                .chain(s.far.iter().copied())
                .chain(s.strips.iter().map(|(_, on)| *on))
        })
        .filter_map(|on| match on {
            On::Side(k, own) if !plan.between.contains(&k) => Some(side(k, 1 - own)),
            _ => None,
        })
        .collect();
    for f in mesh.boundary.iter().filter(|f| sides.contains(&f.patch)) {
        beside.join_side(&f.nodes, name(Across::Side(f.patch)));
    }
    let mut unmatched = 0usize;
    let mut out = Vec::with_capacity(plan.solids.len());
    for (index, s) in plan.solids.iter().enumerate() {
        let patch = |on: On| match on {
            On::Hull(tag) => hull(tag),
            On::Side(k, own) => side(k, own),
        };
        // the neighbours' points on the solid's contacts
        let theirs: HashSet<usize> = (s.start.iter().map(|(_, on)| *on))
            .chain(s.far.iter().copied())
            .chain(s.strips.iter().map(|(_, on)| *on))
            .filter_map(|on| match on {
                On::Side(k, own) if !plan.between.contains(&k) => Some(side(k, 1 - own)),
                _ => None,
            })
            .collect();
        let mut there: HashSet<(i64, i64, i64)> = HashSet::new();
        for f in mesh.boundary.iter().filter(|f| theirs.contains(&f.patch)) {
            for &v in &f.nodes {
                there.insert(cell(mesh.points[v]));
            }
        }
        let found = |x: Vec3| {
            let c = cell(x);
            (-1..=1).any(|dx| {
                (-1..=1)
                    .any(|dy| (-1..=1).any(|dz| there.contains(&(c.0 + dx, c.1 + dy, c.2 + dz))))
            })
        };
        // every triangle of the solid's surface, and whether a neighbour
        // lies on it
        let far_of = |v: usize| s.columns[&v][s.columns[&v].len() - 1];
        let meshed = |on: &On| matches!(on, On::Side(k, _) if !plan.between.contains(k));
        let mut surface: Vec<([usize; 3], bool)> = Vec::new();
        for ((t, on), far_on) in s.start.iter().zip(&s.far) {
            surface.push((*t, meshed(on)));
            surface.push((t.map(far_of), meshed(far_on)));
        }
        for (q, on) in &s.strips {
            for t in q.triangles {
                surface.push((t, meshed(on)));
            }
        }
        let mut corners = Corners::default();
        // the faces on the other side of the solid's contacts, by their
        // corners: those of the cells of a meshed neighbour, and those of
        // a swept solid built before this one
        let across: HashSet<usize> = (s.start.iter().map(|(_, on)| *on))
            .chain(s.far.iter().copied())
            .chain(s.strips.iter().map(|(_, on)| *on))
            .filter_map(|on| match on {
                On::Side(k, own) => Some(side(k, 1 - own)),
                On::Hull(_) => None,
            })
            .collect();
        // one number for all points within the weld's reach of each other
        let mut numbers: HashMap<(i64, i64, i64), usize> = HashMap::new();
        let number = |numbers: &HashMap<(i64, i64, i64), usize>, x: Vec3| {
            let c = cell(x);
            (-1..=1).find_map(|dx| {
                (-1..=1).find_map(|dy| {
                    (-1..=1).find_map(|dz| numbers.get(&(c.0 + dx, c.1 + dy, c.2 + dz)).copied())
                })
            })
        };
        let mut owners: HashMap<[usize; 3], usize> = HashMap::new();
        for (fi, f) in mesh.boundary.iter().enumerate() {
            if !across.contains(&f.patch) {
                continue;
            }
            let &[a, b, c] = &f.nodes[..] else { continue };
            let key = [a, b, c].map(|v| {
                let x = mesh.points[v];
                number(&numbers, x).unwrap_or_else(|| {
                    let n = numbers.len();
                    numbers.insert(cell(x), n);
                    n
                })
            });
            owners.insert(sorted3(key), fi);
        }
        let mut left = 0;
        let mut lost: Option<Vec3> = None;
        let mut place = |flat: Vec3, lift: Option<&Vec3>, shared: bool| -> Option<Vec3> {
            let moved = lift.map(|&d| flat + d);
            if !shared {
                return moved;
            }
            match moved {
                Some(x) if found(x) => Some(x),
                _ if found(flat) => {
                    left += usize::from(moved.is_some());
                    None
                }
                _ => {
                    lost.get_or_insert(moved.unwrap_or(flat));
                    None
                }
            }
        };
        // an edge is shared when any triangle on it is
        let mut edges: BTreeMap<[usize; 2], bool> = BTreeMap::new();
        for (t, shared) in &surface {
            for j in 0..3 {
                *edges.entry(sorted2(t[j], t[(j + 1) % 3])).or_default() |= *shared;
            }
            let key = sorted3(*t);
            let flat = (plan.points[t[0]] + plan.points[t[1]] + plan.points[t[2]]) / 3.0;
            if let Some(x) = place(flat, plan.faces.get(&key), *shared) {
                corners.faces.insert(key, x);
            }
        }
        for (e, shared) in edges {
            let flat = (plan.points[e[0]] + plan.points[e[1]]) * 0.5;
            if let Some(x) = place(flat, plan.edges.get(&e), shared) {
                corners.edges.insert(e, x);
            }
        }
        if let Some(x) = lost {
            return Err(format!(
                "a corner of a face of a swept solid has no point of its neighbour at ({:.6}, {:.6}, {:.6})",
                x.x, x.y, x.z
            ));
        }
        // the cell across every small triangle of the solid's contacts
        // (`Corners::across`): the owner of the face found there, or on
        // a contact with a swept solid that is built later the cell that
        // solid will have there
        let edge_at = |e: [usize; 2]| {
            (corners.edges.get(&e).copied())
                .unwrap_or((plan.points[e[0]] + plan.points[e[1]]) * 0.5)
        };
        // the face of the mesh at a small triangle of the solid
        let mut face_of: HashMap<Piece, usize> = HashMap::new();
        let faces = (s.start.iter().zip(&s.far))
            .flat_map(|((t, on), far_on)| [(*t, *on), (t.map(far_of), *far_on)])
            .chain((s.strips.iter()).flat_map(|(q, on)| q.triangles.map(|t| (t, *on))));
        for (t, on) in faces {
            let On::Side(k, _) = on else { continue };
            let key = sorted3(t);
            let flat = (plan.points[t[0]] + plan.points[t[1]] + plan.points[t[2]]) / 3.0;
            let centre = number(&numbers, corners.faces.get(&key).copied().unwrap_or(flat));
            let later = (planned.get(&key).into_iter().flatten()).find(|x| x.0 != index);
            for j in 0..3 {
                let v = t[j];
                for x in [t[(j + 1) % 3], t[(j + 2) % 3]] {
                    let found = (|| {
                        let at = number(&numbers, plan.points[v])?;
                        let middle = number(&numbers, edge_at(sorted2(v, x)))?;
                        owners.get(&sorted3([at, middle, centre?])).copied()
                    })();
                    let cell_across = match (found, later) {
                        (Some(fi), _) => {
                            face_of.insert((key, v, x), fi);
                            Some(Across::Cell(mesh.boundary[fi].owner))
                        }
                        (None, Some(&(other, layer))) if plan.between.contains(&k) => {
                            (column_of[other].get(&v))
                                .map(|&column| Across::Planned(other, column, layer))
                        }
                        _ => None,
                    };
                    match cell_across {
                        Some(a) => {
                            corners.across.insert((key, v, x), name(a));
                        }
                        None => unmatched += 1,
                    }
                }
            }
        }
        let solid = SweptSolid {
            start: s.start.iter().map(|&(t, on)| (t, patch(on))).collect(),
            far_patch: s.far.iter().map(|&on| patch(on)).collect(),
            columns: s.columns.clone(),
            layers: s.layers,
            strips: (s.strips.iter())
                .map(|&(q, on)| StripQuad {
                    patch: patch(on),
                    ..q
                })
                .collect(),
        };
        // the cells across the solid's faces, and those of them that
        // fail as they were judged so far
        let mut touched: Vec<usize> =
            (face_of.values().map(|&fi| mesh.boundary[fi].owner)).collect();
        touched.sort_unstable();
        touched.dedup();
        let before: HashSet<usize> = (beside.failing(&mesh.points, &mesh.cells, &touched))
            .into_iter()
            .collect();
        let first = mesh.cells.len();
        let mut why: Option<String> = None;
        // the cells of the block across which a cell of the mesh fails
        // once its faces are joined per cell of the block
        let mut judge = |block: &duct::swept::Block| -> Vec<usize> {
            let mut here: HashMap<usize, Vec<usize>> = HashMap::new();
            for (face, piece) in block.boundary.iter().zip(&block.pieces) {
                let Some(&fi) = piece.as_ref().and_then(|p| face_of.get(p)) else {
                    continue;
                };
                let across = &mesh.boundary[fi];
                if let Err(e) =
                    beside.join_cell(&across.nodes, name(Across::Cell(first + face.owner)))
                {
                    why.get_or_insert(e);
                }
                here.entry(across.owner).or_default().push(face.owner);
            }
            (beside.failing(&mesh.points, &mesh.cells, &touched))
                .into_iter()
                .filter(|c| !before.contains(c))
                .flat_map(|c| here.remove(&c).unwrap_or_default())
                .collect()
        };
        let block = duct::swept::build(&plan.points, &solid, &corners, &mut judge)?;
        if let Some(why) = why {
            return Err(why);
        }
        let check = block.check(patches)?;
        out.push(Built {
            region: s.region,
            cells: block.cells.len(),
            volume: block.volume,
            maximum_non_orthogonality: check.inner_non_orthogonality,
            faces_above_70: check.inner_faces_above_70,
            corners_left: left,
            columns_cut: block.columns_cut,
            cells_from_cuts: block.cells_from_cuts,
        });
        let names_across = block.across.clone();
        let faces_before = mesh.boundary.len();
        block.append_to(mesh, &check);
        // the block's cells beside the solids built after it
        beside.add(&mesh.cells, first);
        for (f, across) in mesh.boundary[faces_before..].iter().zip(&names_across) {
            if let Some(a) = across {
                beside.join_cell(&f.nodes, *a)?;
            }
        }
    }
    if unmatched > 0 && mesh_algorithms::trace_enabled() {
        eprintln!(
            "kofl trace: swept prisms: {unmatched} small triangles on a contact have no face of a neighbour"
        );
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One prism as a swept solid (region 1): its start triangle is the
    /// contact with region 0 below it, two of its sides and its far end
    /// lie on the outer boundary, the side over the rim edge 0-1 is the
    /// contact with region 2. Answers the plan of the solid in a scaffold
    /// with the inner triangles `shells` and `extra` points.
    fn plan_in(shells: &[([usize; 3], usize)], extra: &[Vec3]) -> Result<Planned, String> {
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let mut points = vec![
            v(0.0, 0.0, 0.0),
            v(1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 1.0),
            v(0.0, 1.0, 1.0),
        ];
        points.extend_from_slice(extra);
        let hull = [[3, 4, 5], [1, 2, 5], [1, 5, 4], [2, 0, 3], [2, 3, 5]];
        let scaffold = Scaffold {
            points,
            boundary: hull.iter().map(|&t| (t, 7)).collect(),
            shells: shells.to_vec(),
            ..Scaffold::default()
        };
        let pairs = [(0, 1), (1, 2)];
        let kept: Mirrored = Ok(Mirror {
            start: vec![[0, 1, 2]],
            far: BTreeMap::from([(0, 3), (1, 4), (2, 5)]),
            columns: BTreeMap::from([(0, vec![0, 3]), (1, vec![1, 4]), (2, vec![2, 5])]),
            rim: vec![[0, 1], [1, 2], [2, 0]],
            layers: 1,
        });
        (plan(&scaffold, &pairs, &[(1, &kept)]).into_iter().next())
            .unwrap_or_else(|| Err("no plan".into()))
    }

    // Keep rule (MD-24). Invariant: every face of a swept solid must be
    // a surface triangle of the scaffold, a side quadrilateral with either
    // diagonal (the one the scaffold has is the one the cells take), and
    // the plan says what each lies on: the outer boundary or a contact,
    // wound out of the solid. Otherwise the solid is refused with the
    // reason, which is what gives it back to the polyhedral cells; a
    // solid the scaffold builder let go is refused with the builder's
    // reason. Breaks when a changed contact is accepted (the prisms then
    // list faces the neighbour's cells do not have and the weld leaves
    // holes between the zones), when the winding of a contact is taken
    // from the wrong side of its pair, or when a solid that was let go
    // is planned all the same. No fast mesh run has a scaffold that
    // changes a contact, only the heat exchanger's full run.
    #[test]
    fn a_swept_solid_needs_its_faces_in_the_scaffold() {
        // as built: the start seen from inside the solid, wound out of it
        let drawn = [([0, 1, 2], 0), ([0, 1, 4], 1), ([0, 4, 3], 1)];
        let found = plan_in(&drawn, &[]).unwrap_or_else(|why| panic!("{why}"));
        assert_eq!(found.region, 1);
        assert_eq!(found.start, [([0, 2, 1], On::Side(0, 0))]);
        assert_eq!(found.far, [On::Hull(7)]);
        assert_eq!(found.columns.len(), 3);
        assert_eq!(found.columns[&0], [0, 3]);
        let on: Vec<On> = found.strips.iter().map(|s| s.1).collect();
        assert_eq!(on, [On::Side(1, 1), On::Hull(7), On::Hull(7)]);
        assert_eq!(found.strips[0].0.triangles, [[0, 1, 4], [0, 4, 3]]);
        // the scaffold took the other diagonal of the side: the cells
        // take that one
        let turned = [([0, 1, 2], 0), ([0, 1, 3], 1), ([1, 4, 3], 1)];
        let found = plan_in(&turned, &[]).unwrap_or_else(|why| panic!("{why}"));
        assert_eq!(found.strips[0].0.triangles, [[0, 1, 3], [1, 4, 3]]);
        // a point of the recovery in the start face, in the side
        let centre = Vec3::new(0.3, 0.3, 0.0);
        let split = [
            ([0, 1, 6], 0),
            ([1, 2, 6], 0),
            ([2, 0, 6], 0),
            ([0, 1, 4], 1),
            ([0, 4, 3], 1),
        ];
        let why = plan_in(&split, &[centre]).err().unwrap_or_default();
        assert!(why.contains("changed a triangle of its faces"), "{why}");
        let middle = Vec3::new(0.5, 0.0, 0.5);
        let split = [
            ([0, 1, 2], 0),
            ([0, 1, 6], 1),
            ([1, 4, 6], 1),
            ([4, 3, 6], 1),
            ([3, 0, 6], 1),
        ];
        let why = plan_in(&split, &[middle]).err().unwrap_or_default();
        assert!(
            why.contains("changed a quadrilateral of its side faces"),
            "{why}"
        );
        // a solid the builder let go keeps the builder's reason
        let gone: Mirrored = Err("its two ends need too many points".into());
        let scaffold = Scaffold::default();
        let plans = plan(&scaffold, &[(0, 1)], &[(1, &gone)]);
        let why: Vec<String> = plans.into_iter().filter_map(Result::err).collect();
        assert_eq!(why, ["its two ends need too many points"]);
    }
}
