//! The swept solids of an assembly in the volume mesh (MD-24): their
//! faces are looked up in the tetrahedral scaffold, their tetrahedra are
//! taken out before the polyhedral cells are made, and their prism
//! columns ([`mesh_algorithms::duct::swept`]) are added to the finished
//! mesh, where the weld of the contacts joins them to their neighbours.
use std::collections::{BTreeMap, HashMap, HashSet};

use mesh_algorithms::assembly_sweep::Swept;
use mesh_algorithms::duct::swept::{Corners, StripQuad, SweptSolid};
use mesh_algorithms::duct::{self, DuctMesh, Scaffold};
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

/// The surface mesh the scaffold was built from.
pub(crate) struct Wall<'a> {
    pub vertices: &'a [Vec3],
    /// The outer boundary, wound outward, and the tag of every triangle.
    pub hull: &'a [[usize; 3]],
    pub tags: &'a [usize],
    /// The triangles inside with the number of their pair of regions;
    /// the normal points into the pair's second region.
    pub inner: &'a [([usize; 3], usize)],
}

/// A triangle as the surface mesh draws it.
#[derive(Clone, Copy)]
enum Drawn {
    Hull([usize; 3], usize),
    Inner([usize; 3], usize),
}

fn sorted3(mut t: [usize; 3]) -> [usize; 3] {
    t.sort_unstable();
    t
}

fn sorted2(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

fn bits(p: Vec3) -> (u64, u64, u64) {
    (p.x.to_bits(), p.y.to_bits(), p.z.to_bits())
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
/// regions are labelled): `swept[i]` is a solid's region and its surface
/// in the vertices of the surface mesh `wall`. A face on the outer
/// boundary or between two swept solids is taken as the surface mesh
/// draws it: no cell of the scaffold has to match it. A face against a
/// region with cells of the scaffold must be in the scaffold as drawn (a
/// strip quadrilateral with either diagonal). Returns one entry per
/// solid: its faces, or why it cannot be built as a sweep.
pub(crate) fn plan(
    scaffold: &Scaffold,
    wall: &Wall,
    pairs: &[(usize, usize)],
    swept: &[(usize, &Swept)],
) -> Vec<Result<Planned, String>> {
    let vertices = wall.vertices;
    let asked: HashSet<usize> = swept.iter().map(|&(region, _)| region).collect();
    // the triangles of the surface mesh, by their vertices there
    let drawn: HashMap<[usize; 3], Drawn> = (wall.hull.iter().zip(wall.tags))
        .map(|(&t, &tag)| (sorted3(t), Drawn::Hull(t, tag)))
        .chain((wall.inner.iter()).map(|&(t, k)| (sorted3(t), Drawn::Inner(t, k))))
        .collect();
    let at: HashMap<(u64, u64, u64), usize> = (scaffold.points.iter().enumerate())
        .map(|(i, &p)| (bits(p), i))
        .collect();
    let id = |v: usize| -> Result<usize, String> {
        (vertices.get(v).and_then(|&p| at.get(&bits(p)).copied()))
            .ok_or_else(|| "the tetrahedral scaffold lost a point of its faces".to_string())
    };
    let hull: HashMap<[usize; 3], usize> = (scaffold.boundary.iter().enumerate())
        .map(|(i, (t, _))| (sorted3(*t), i))
        .collect();
    let shell: HashMap<[usize; 3], usize> = (scaffold.shells.iter().enumerate())
        .map(|(i, (t, _))| (sorted3(*t), i))
        .collect();
    let one = |region: usize, s: &Swept| -> Result<Planned, String> {
        let see = |t: [usize; 3]| seen(scaffold, pairs, region, &hull, &shell, t);
        let ids =
            |t: [usize; 3]| -> Result<[usize; 3], String> { Ok([id(t[0])?, id(t[1])?, id(t[2])?]) };
        // A triangle of the surface mesh that nothing of the scaffold
        // has to match: on the outer boundary, or between two swept
        // solids. Wound out of the solid, in scaffold vertices.
        let free = |t: [usize; 3]| -> Option<Result<([usize; 3], On), String>> {
            match *drawn.get(&sorted3(t))? {
                Drawn::Hull(tri, tag) => Some(ids(tri).map(|tri| (tri, On::Hull(tag)))),
                Drawn::Inner(tri, k) => {
                    let &(behind, into) = pairs.get(k)?;
                    if into == region && asked.contains(&behind) {
                        Some(ids([tri[0], tri[2], tri[1]]).map(|tri| (tri, On::Side(k, 0))))
                    } else if behind == region && asked.contains(&into) {
                        Some(ids(tri).map(|tri| (tri, On::Side(k, 1))))
                    } else {
                        None
                    }
                }
            }
        };
        let face = |t: [usize; 3]| -> Result<([usize; 3], On), String> {
            match free(t) {
                Some(found) => found,
                None => see(ids(t)?),
            }
        };
        let far_of = |v: usize| -> Result<usize, String> {
            (s.far.get(&v).copied())
                .ok_or_else(|| "a point of the start end has no image".to_string())
        };
        let mut start = Vec::with_capacity(s.master_triangles.len());
        let mut far = Vec::with_capacity(s.master_triangles.len());
        let mut columns: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for t in &s.master_triangles {
            let here = ids(*t)?;
            start.push(face(*t)?);
            far.push(face([far_of(t[0])?, far_of(t[1])?, far_of(t[2])?])?.1);
            for (&v, &sv) in t.iter().zip(&here) {
                if columns.contains_key(&sv) {
                    continue;
                }
                let column: Vec<usize> = match s.columns.get(&v) {
                    Some(c) => c.iter().map(|&x| id(x)).collect::<Result<_, _>>()?,
                    None => vec![sv, id(far_of(v)?)?],
                };
                columns.insert(sv, column);
            }
        }
        let mut strips = Vec::with_capacity(s.rim.len() * s.layers);
        for &[a, b] in &s.rim {
            let (sa, sb) = (id(a)?, id(b)?);
            let (ca, cb) = (&columns[&sa], &columns[&sb]);
            if ca.len() != s.layers + 1 || cb.len() != s.layers + 1 {
                return Err("a point of the rim has no point per layer".into());
            }
            let (Some(wa), Some(wb)) = (s.columns.get(&a), s.columns.get(&b)) else {
                return Err("a point of the rim has no point per layer".into());
            };
            if wa.len() != s.layers + 1 || wb.len() != s.layers + 1 {
                return Err("a point of the rim has no point per layer".into());
            }
            for k in 0..s.layers {
                let ways = |q: [usize; 4]| {
                    [
                        [[q[0], q[1], q[2]], [q[0], q[2], q[3]]],
                        [[q[0], q[1], q[3]], [q[1], q[2], q[3]]],
                    ]
                };
                // as the surface mesh draws it where nothing has to
                // match, else as the scaffold has it, either diagonal
                let drawn_way = ways([wa[k], wb[k], wb[k + 1], wa[k + 1]])
                    .iter()
                    .find_map(|w| {
                        let (t, on) = free(w[0])?.ok()?;
                        let (u, on_u) = free(w[1])?.ok()?;
                        (on == on_u).then_some(([t, u], on))
                    });
                let found = drawn_way.or_else(|| {
                    ways([ca[k], cb[k], cb[k + 1], ca[k + 1]])
                        .iter()
                        .find_map(|w| {
                            let (t, on) = see(w[0]).ok()?;
                            let (u, on_u) = see(w[1]).ok()?;
                            (on == on_u).then_some(([t, u], on))
                        })
                });
                let Some((triangles, on)) = found else {
                    return Err(
                        "the tetrahedral scaffold changed a quadrilateral of its side faces".into(),
                    );
                };
                strips.push((
                    StripQuad {
                        edge: [sa, sb],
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
    swept.iter().map(|&(region, s)| one(region, s)).collect()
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
    let mut out = Vec::with_capacity(plan.solids.len());
    for s in &plan.solids {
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
        let block = duct::swept::build(&plan.points, &solid, &corners)?;
        let check = block.check(patches)?;
        out.push(Built {
            region: s.region,
            cells: block.cells.len(),
            volume: block.volume,
            maximum_non_orthogonality: check.inner_non_orthogonality,
            faces_above_70: check.inner_faces_above_70,
            corners_left: left,
        });
        block.append_to(mesh, &check);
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
    /// with the inner triangles `shells` (in the vertices of the surface
    /// mesh), whose points are numbered the other way round.
    fn plan_in(shells: &[([usize; 3], usize)], extra: &[Vec3]) -> Result<Planned, String> {
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let vertices = [
            v(0.0, 0.0, 0.0),
            v(1.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 1.0),
            v(0.0, 1.0, 1.0),
        ];
        let hull = [[3, 4, 5], [1, 2, 5], [1, 5, 4], [2, 0, 3], [2, 3, 5]];
        let tags = [7; 5];
        let inner = [([0, 1, 2], 0), ([0, 1, 4], 1), ([0, 4, 3], 1)];
        let pairs = [(0, 1), (1, 2)];
        let swept = Swept {
            body: 0,
            master: 0,
            layers: 1,
            far: BTreeMap::from([(0, 3), (1, 4), (2, 5)]),
            columns: BTreeMap::from([(0, vec![0, 3]), (1, vec![1, 4]), (2, vec![2, 5])]),
            master_triangles: vec![[0, 1, 2]],
            rim: vec![[0, 1], [1, 2], [2, 0]],
            moved: 0,
            fanned: 0,
            flipped: 0,
        };
        // the scaffold numbers the points the other way round
        let last = vertices.len() - 1;
        let s = |i: usize| if i <= last { last - i } else { i };
        let mut points: Vec<Vec3> = vertices.iter().rev().copied().collect();
        points.extend_from_slice(extra);
        let scaffold = Scaffold {
            points,
            shells: (shells.iter()).map(|&(t, k)| (t.map(s), k)).collect(),
            ..Scaffold::default()
        };
        let wall = Wall {
            vertices: &vertices,
            hull: &hull,
            tags: &tags,
            inner: &inner,
        };
        (plan(&scaffold, &wall, &pairs, &[(1, &swept)])
            .into_iter()
            .next())
        .unwrap_or_else(|| Err("no plan".into()))
    }

    // Keep rule (MD-24). Invariant: a face of a swept solid against a
    // neighbour with cells of the scaffold must be in the scaffold as the
    // surface mesh drew it, a side quadrilateral with either diagonal (the
    // one the scaffold has is the one the cells take); a face on the outer
    // boundary needs no match. Otherwise the solid is refused with the
    // reason, which is what gives it back to the polyhedral cells. Breaks
    // when a changed contact is accepted (the prisms then list faces the
    // neighbour's cells do not have and the weld leaves holes between the
    // zones), or when the diagonal of a side is taken from the surface
    // mesh instead of the scaffold. No fast mesh run has a scaffold that
    // changes a contact, only the heat exchanger's full run.
    #[test]
    fn a_swept_solid_needs_its_contacts_in_the_scaffold_as_drawn() {
        // as drawn: the start seen from inside the solid, wound out of it
        let drawn = [([0, 1, 2], 0), ([0, 1, 4], 1), ([0, 4, 3], 1)];
        let found = plan_in(&drawn, &[]).unwrap_or_else(|why| panic!("{why}"));
        assert_eq!(found.region, 1);
        assert_eq!(found.start, [([5, 3, 4], On::Side(0, 0))]);
        assert_eq!(found.far, [On::Hull(7)]);
        assert_eq!(found.columns.len(), 3);
        assert_eq!(found.columns[&5], [5, 2]);
        let on: Vec<On> = found.strips.iter().map(|s| s.1).collect();
        assert_eq!(on, [On::Side(1, 1), On::Hull(7), On::Hull(7)]);
        assert_eq!(found.strips[0].0.triangles, [[5, 4, 1], [5, 1, 2]]);
        // the scaffold took the other diagonal of the side: the cells
        // take that one
        let turned = [([0, 1, 2], 0), ([0, 1, 3], 1), ([1, 4, 3], 1)];
        let found = plan_in(&turned, &[]).unwrap_or_else(|why| panic!("{why}"));
        assert_eq!(found.strips[0].0.triangles, [[5, 4, 2], [4, 1, 2]]);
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
    }
}
