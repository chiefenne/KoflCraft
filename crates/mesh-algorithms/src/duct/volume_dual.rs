//! Vertex-centred median dual of a volume-filling tetrahedral scaffold.
use super::polyhedral::short;
use super::*;
use mesh_core::geometry::PatchId;
use mesh_geometry::SurfaceTriangle;
use std::collections::{HashMap, HashSet};

/// Moves of the corners of the polyhedral wall faces onto the exact
/// geometry behind the surface mesh (a CAD model): the midpoint of a
/// surface edge and the centre of a surface triangle, each by the sorted
/// scaffold vertices of the edge or triangle (the vertices before the
/// crack: a copy stands for its original). The vertices of the surface
/// mesh lie on that geometry already; its edges and triangles are chords
/// and flat pieces, and the corners of the dual cells on a wall are their
/// midpoints and centres. `mesh_algorithms::exact_source::wall_lift`
/// makes the table.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WallLift {
    pub edges: HashMap<[usize; 2], Vec3>,
    pub faces: HashMap<[usize; 3], Vec3>,
    /// The original of every vertex copied at a crack
    /// ([`crack_shells`] fills it in; [`Scaffold::twins`] may lose pairs
    /// afterwards).
    pub copies: HashMap<usize, usize>,
}

impl WallLift {
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty() && self.faces.is_empty()
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scaffold {
    pub points: Vec<Vec3>,
    pub boundary: Vec<([usize; 3], usize)>,
    /// Boundary tags whose faces are shared with the cells of a block
    /// that is added after these cells are built (the prisms of a swept
    /// solid, MD-24), each cell here with one cell there: the hand-off
    /// joins the faces of one cell into one polygon, so the check of the
    /// cells as exported does too.
    pub joined: HashSet<usize>,
    pub tetrahedra: Vec<[usize; 4]>,
    /// Zero-thickness shell triangles inside the domain (SHL-01), each a
    /// face of two tetrahedra, counter-clockwise about its shell's normal,
    /// with the shell's index. [`crack`](super::crack_shells) turns them
    /// into boundary faces on both sides.
    pub shells: Vec<([usize; 3], usize)>,
    /// After cracking: (copy, original) for every node doubled at a shell.
    pub twins: Vec<(usize, usize)>,
    /// After cracking: the boundary tags of the two sides of each shell
    /// (front: the side its normal points into).
    pub shell_sides: Vec<(usize, usize)>,
    /// The layer rows at the rims of the caps are fixed by someone else
    /// (the cuts of a sweep fill, whose rows the sweep placed): the layers
    /// at a rim vertex never retract, its free wall neighbours give way
    /// ([`front::Front::yield_to`]). Otherwise a rim vertex yields itself.
    pub fixed_rims: bool,
    /// Boundary tags of sides that are welded to a twin side after the
    /// build (a rotor-stator interface): a dual cell split into parts keeps,
    /// in each part, its faces on such a side as one disk, so the weld
    /// gives one face between two cells.
    pub weld_sides: Vec<usize>,
    /// Boundary tags of the two sides of a contact between two regions
    /// without wall layers (two solids, MD-06): a dual cell that lies
    /// round an edge of such a contact (the contact turns by more than
    /// 30 degrees there) is split into one part per plane, so that it
    /// shares one flat face per plane with the cell across, not one bent
    /// face that cuts the edge off.
    pub crease_sides: Vec<usize>,
    /// Points known to lie inside a region, each with the region's
    /// number: for a region that touches no other region, which no inner
    /// surface names (regions in groups that touch nowhere).
    pub region_points: Vec<(Vec3, usize)>,
    /// Boundary tags of contact sides that lie on a region without wall
    /// layers beside one that grows them (a solid beside a fluid, MD-13):
    /// the closed piece of the boundary with such a side never moves, and
    /// is left out of the collision and gap measures of the layers, since
    /// its side lies on the layered side of the other region.
    pub passive_sides: Vec<usize>,
    /// The largest share of the layer height at each point (empty or
    /// shorter than the points: no limit there; 1 where a point has none): the layers on a narrow ring
    /// between two kept lines are limited by its width (FE-06).
    pub layer_limit: Vec<f64>,
    /// Merge the two cells of an interior face more than this many degrees
    /// non-orthogonal into one where that makes the faces around them
    /// better ([`super::merge`]); none: no merge.
    pub merge_above: Option<f64>,
    /// Grow the wall layers along the plain mitres and wall normals, with
    /// no smooth field beside concave edges (BL-12).
    pub plain_growth: bool,
    /// The first layers that keep their height where a stack is squeezed
    /// ([`mesh_layers::Stack`]; 0: every layer takes its share).
    pub keep_first_layers: usize,
    /// Moves of the wall corners of the cells onto the exact geometry
    /// (empty: none). The corners of every layer row over a surface edge
    /// or triangle move by the same vector, so the layers keep their
    /// heights; the cells beside them take up the difference.
    pub lift: WallLift,
}

#[derive(Default)]
struct Subdivision<'a> {
    edges: HashMap<[usize; 2], usize>,
    triangles: HashMap<[usize; 3], usize>,
    lift: Option<Lifted<'a>>,
}

/// The moves of a [`WallLift`] for the points of a layer front.
struct Lifted<'a> {
    table: &'a WallLift,
    /// The scaffold vertex (before the crack) under each point of the
    /// front: of a surface vertex itself, of a point of a layer row the
    /// surface vertex it grew from.
    origin: Vec<usize>,
    /// The points that were moved, each with its move and what it is the
    /// corner of.
    moved: HashMap<usize, (Vec3, LiftKey)>,
    /// Moves taken back because a piece of a cell folded with them
    /// (`settle_lift`).
    dropped: HashSet<LiftKey>,
}

/// The surface edge or triangle a moved corner belongs to, by its sorted
/// scaffold vertices before the crack.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum LiftKey {
    Edge([usize; 2]),
    Face([usize; 3]),
}

impl Lifted<'_> {
    fn origin<const N: usize>(&self, ids: [usize; N]) -> Option<[usize; N]> {
        let mut out = [0; N];
        for (o, i) in out.iter_mut().zip(ids) {
            *o = *self.origin.get(i)?;
        }
        Some(sorted(out))
    }
    fn edge(&self, ids: [usize; 2]) -> Option<(Vec3, LiftKey)> {
        let key = self.origin(ids)?;
        let d = *self.table.edges.get(&key)?;
        Some((d, LiftKey::Edge(key))).filter(|(_, k)| !self.dropped.contains(k))
    }
    fn face(&self, ids: [usize; 3]) -> Option<(Vec3, LiftKey)> {
        let key = self.origin(ids)?;
        let d = *self.table.faces.get(&key)?;
        Some((d, LiftKey::Face(key))).filter(|(_, k)| !self.dropped.contains(k))
    }
}

fn sorted<const N: usize>(mut ids: [usize; N]) -> [usize; N] {
    ids.sort_unstable();
    ids
}

fn center(points: &mut Vec<Vec3>, ids: &[usize]) -> usize {
    let i = points.len();
    points.push(mean(points, ids));
    i
}

impl Subdivision<'_> {
    fn mid(&mut self, p: &mut Vec<Vec3>, a: usize, b: usize) -> usize {
        let edge = sorted([a, b]);
        if let Some(&i) = self.edges.get(&edge) {
            return i;
        }
        let i = center(p, &edge);
        if let Some(lift) = &mut self.lift
            && let Some((d, key)) = lift.edge(edge)
        {
            p[i] = p[i] + d;
            lift.moved.insert(i, (d, key));
        }
        self.edges.insert(edge, i);
        i
    }
    fn face(&mut self, p: &mut Vec<Vec3>, ids: [usize; 3]) -> usize {
        let key = sorted(ids);
        if let Some(&i) = self.triangles.get(&key) {
            return i;
        }
        let i = center(p, &key);
        if let Some(lift) = &mut self.lift
            && let Some((d, key)) = lift.face(key)
        {
            p[i] = p[i] + d;
            lift.moved.insert(i, (d, key));
        }
        self.triangles.insert(key, i);
        i
    }
    fn split(&mut self, p: &mut Vec<Vec3>, t: [usize; 3]) -> [[usize; 3]; 6] {
        let f = self.face(p, t);
        let m = [
            self.mid(p, t[0], t[1]),
            self.mid(p, t[1], t[2]),
            self.mid(p, t[2], t[0]),
        ];
        std::array::from_fn(|i| {
            let j = i / 2;
            if i % 2 == 0 {
                [t[j], m[j], f]
            } else {
                [t[j], f, m[(j + 2) % 3]]
            }
        })
    }
}

// The six subwedges exactly partition the original linear wedge, including
// its bilinear side surfaces (unless their corners are moved onto the
// exact wall, see `WallLift`: then they fill the wedges together, each
// with its neighbours' faces). Their end triangles match the core dual
// pieces.
fn split_layers(front: &mut front::Front, cuts: &mut Subdivision) -> Result<(), String> {
    let mut patches = HashMap::new();
    let p = &mut front.points;
    for f in front.boundary.drain(..) {
        let mut add = |nodes: Vec<usize>| {
            let mut key = nodes;
            key.sort_unstable();
            patches.insert(key, f.patch);
        };
        match f.nodes[..] {
            [a, b, c] => {
                for t in cuts.split(p, [a, b, c]) {
                    add(t.to_vec())
                }
            }
            [a, b, c, d] => {
                let lo = cuts.mid(p, a, b);
                let hi = cuts.mid(p, c, d);
                add(vec![a, lo, hi, d]);
                add(vec![lo, b, c, hi]);
            }
            _ => return Err("unexpected layer boundary face".into()),
        }
    }
    let coarse = std::mem::take(&mut front.cells);
    for c in coarse {
        let Element::Wedge([a, b, c0, d, e, f]) = c.element else {
            return Err("expected layer prism".into());
        };
        let first = cuts.split(p, [a, b, c0]);
        let last = cuts.split(p, [d, e, f]);
        for ([a, b, c0], [d, e, f]) in first.into_iter().zip(last) {
            let element = Element::Wedge([a, b, c0, d, e, f]);
            for nodes in element.faces() {
                let mut key = nodes.clone();
                key.sort_unstable();
                if let Some(patch) = patches.remove(&key) {
                    front.boundary.push(BoundaryFace {
                        nodes,
                        patch,
                        owner: front.cells.len(),
                    });
                }
            }
            front.cells.push(Cell {
                element,
                layer: c.layer,
                region: 0,
            });
        }
    }
    if !patches.is_empty() {
        return Err("missing subdivided prism boundary".into());
    }
    Ok(())
}

/// Where a cell of the mesh comes from: a wall layer cell and its
/// sub-wedges, or a core cell, its dual cell and its corner pieces.
#[derive(Clone)]
enum Origin {
    /// The number of its sub-wedges and its column (see
    /// `merge_layer_prisms`). The sub-wedges are those of the cell itself
    /// ([`layer_pieces`]): a copy of them here was a second list of all
    /// sub-wedges of the mesh.
    Layer(usize, usize),
    Core(usize, Vec<usize>),
    /// A cube of a hex core: no dual part, never split.
    Cube,
}

/// The sub-wedges of a layer cell: the wedge itself, or those a polygon
/// prism is made of.
fn layer_pieces(element: &Element) -> Vec<[usize; 6]> {
    match element {
        Element::Wedge(w) => vec![*w],
        Element::Polyhedron(poly) => poly.prism.clone().unwrap_or_default(),
        Element::Tet(_) => Vec::new(),
    }
}

fn sorted_ring(ring: &[usize]) -> Vec<usize> {
    let mut key = ring.to_vec();
    key.sort_unstable();
    key
}

/// Wall triangles around a wall vertex whose normals differ by more than
/// this angle (cos 30°), or that lie on different patches, get separate
/// polygon prisms: the prism stays on one side of a feature line.
const PRISM_SECTOR_COS: f64 = 0.866_025_403_784_438_6;

/// One layer cell made of sub-wedges that share side faces: its faces are
/// the sub-wedge faces not shared inside it, and the sub-wedges stay its
/// exact prism decomposition.
fn prism_cell(p: &[Vec3], pieces: Vec<[usize; 6]>, layer: usize) -> Cell {
    if let [w] = pieces[..] {
        return Cell {
            element: Element::Wedge(w),
            layer,
            region: 0,
        };
    }
    // the side quadrilaterals two sub-wedges share are inside the cell (end
    // triangles never are); faces in the order of `Element::faces`
    let sides = |[a, b, c, d, e, f]: [usize; 6]| [[a, b, e, d], [b, c, f, e], [c, a, d, f]];
    let mut keys: Vec<[usize; 4]> = pieces
        .iter()
        .flat_map(|&w| sides(w))
        .map(|mut q| {
            q.sort_unstable();
            q
        })
        .collect();
    keys.sort_unstable();
    let inside = |q: &[usize; 4]| {
        let mut key = *q;
        key.sort_unstable();
        let at = keys.partition_point(|k| *k < key);
        keys.get(at + 1) == Some(&key)
    };
    let mut faces = Faces::default();
    for &w in &pieces {
        let [a, b, c, d, e, f] = w;
        faces.push(&[a, c, b]);
        faces.push(&[d, e, f]);
        for q in sides(w).iter().filter(|q| !inside(q)) {
            faces.push(q);
        }
    }
    let volume: f64 = pieces
        .iter()
        .map(|w| verify::wedge(w.map(|i| p[i])).1)
        .sum();
    let interior =
        pieces.iter().flatten().fold(Vec3::ZERO, |s, &v| s + p[v]) / (6 * pieces.len()) as f64;
    let mut poly = Polyhedron::with_faces(faces, interior, None, volume);
    poly.prism = Some(pieces);
    Cell {
        element: Element::Polyhedron(Box::new(poly)),
        layer,
        region: 0,
    }
}

/// The polygon prisms of one wall layer: the corners of the wall triangles
/// (corner `j` of triangle `k` is `3 k + j`) grouped by wall vertex into
/// sectors, so that the triangles of a sector lie on one patch and each
/// turns by less than 30° from its neighbour across their shared edge. A
/// triangle without a patch stays apart. Returns each corner's sector, named
/// by its first corner; the number of polygon prisms per layer is the
/// number of corners that name their own sector.
pub fn prism_sectors(
    points: &[Vec3],
    triangles: &[[usize; 3]],
    patches: &[Option<usize>],
) -> Vec<usize> {
    let normal = |t: [usize; 3]| {
        let [a, b, c] = t.map(|v| points[v]);
        let n = (b - a).cross(c - a);
        n / n.length()
    };
    // union-find over the corners
    let mut parent: Vec<usize> = (0..3 * triangles.len()).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut edges: Vec<([usize; 2], usize)> = Vec::with_capacity(3 * triangles.len());
    for (k, t) in triangles.iter().enumerate() {
        for j in 0..3 {
            edges.push((sorted([t[j], t[(j + 1) % 3]]), k));
        }
    }
    edges.sort_unstable();
    for pair in edges.chunk_by(|a, b| a.0 == b.0) {
        let [(edge, k), (_, l)] = pair[..] else {
            continue;
        };
        let patch = patches.get(k).copied().flatten();
        let smooth = normal(triangles[k]).dot(normal(triangles[l])) >= PRISM_SECTOR_COS;
        if patch.is_none() || patch != patches.get(l).copied().flatten() || !smooth {
            continue;
        }
        let (tk, tl) = (triangles[k], triangles[l]);
        for v in edge {
            let (Some(i), Some(j)) = (
                tk.iter().position(|&x| x == v),
                tl.iter().position(|&x| x == v),
            ) else {
                continue;
            };
            let (a, b) = (find(&mut parent, 3 * k + i), find(&mut parent, 3 * l + j));
            parent[a.max(b)] = a.min(b);
        }
    }
    (0..parent.len()).map(|x| find(&mut parent, x)).collect()
}

/// The least distance of the centre of a wall cell to each of its wall
/// triangles, in shares of the height of the cell (a flat cell has 0.5).
/// The solver takes each triangle of an outer wall as a face of its own
/// and divides by that distance: near zero it gives a single triangle the
/// friction and the heat of many (`research/wall-column-slices.md`).
const LEAST_WALL_DISTANCE: f64 = 0.1;

/// The widest slice of a cut wall column, in degrees at the wall vertex: a
/// wider one turns its corner on the vertex inwards.
const WIDEST_SLICE: f64 = 200.0;

/// How the first cell of a wall column is cut into slices round its wall
/// vertex, so that every slice has its centre in front of each of its wall
/// triangles by [`LEAST_WALL_DISTANCE`]: the fewest slices that do, and of
/// those the cut that keeps the largest distance (a shortest path round
/// the ring of pieces, for every place it can begin at). `pieces` are the
/// sub-wedges of the cell, each with the wall vertex first. Returns the
/// places in `pieces` of each slice, side by side; `None` where the cell
/// can stay whole. Where no cut helps, every triangle corner is a slice.
fn slices(p: &[Vec3], pieces: &[[usize; 6]]) -> Option<Vec<Vec<usize>>> {
    struct Piece {
        volume: f64,
        /// Volume times centre.
        moment: Vec3,
        /// The wall triangle: its first corner, normal into the cell and
        /// area, and its angle at the wall vertex in degrees.
        wall: (Vec3, Vec3, f64),
        angle: f64,
    }
    let n = pieces.len();
    let pieces_of = |order: &[usize]| -> Vec<Piece> {
        let piece = |&k: &usize| {
            let x = pieces[k].map(|v| p[v]);
            let volume = verify::wedge(x).1;
            let (u, v) = (x[1] - x[0], x[2] - x[0]);
            let (normal, length) = (u.cross(v), u.cross(v).length());
            Piece {
                volume,
                moment: x.iter().fold(Vec3::ZERO, |m, &y| m + y) * (volume / 6.0),
                wall: (x[0], normal / length, length / 2.0),
                angle: length.atan2(u.dot(v)).to_degrees(),
            }
        };
        order.iter().map(piece).collect()
    };
    // the least distance of the centre of `len` pieces from `from` on
    let distance = |ring: &[Piece], from: usize, len: usize| {
        let run = || ring.iter().cycle().skip(from).take(len);
        let volume: f64 = run().map(|q| q.volume).sum();
        let centre = run().fold(Vec3::ZERO, |m, q| m + q.moment) / volume;
        let height = volume / run().map(|q| q.wall.2).sum::<f64>();
        run()
            .map(|q| (centre - q.wall.0).dot(q.wall.1) / height)
            .fold(f64::INFINITY, f64::min)
    };
    let all: Vec<usize> = (0..n).collect();
    if distance(&pieces_of(&all), 0, n) >= LEAST_WALL_DISTANCE {
        return None;
    }
    let corners = || Some(all.chunks(2).map(<[_]>::to_vec).collect());
    // the pieces in their order round the vertex: each begins at the wall
    // point where the one before it ends
    let begins: HashMap<usize, usize> = (pieces.iter().enumerate())
        .map(|(k, w)| (w[1], k))
        .collect();
    let ends: std::collections::HashSet<usize> = pieces.iter().map(|w| w[2]).collect();
    let open = (0..n).find(|&k| !ends.contains(&pieces[k][1]));
    let mut order = vec![open.unwrap_or(0)];
    let mut at = order[0];
    while let Some(&next) = begins.get(&pieces[at][2])
        && next != order[0]
        && order.len() < n
    {
        order.push(next);
        at = next;
    }
    if order.len() < n {
        return corners();
    }
    let ring = pieces_of(&order);
    // the distance of every run of pieces that can be a slice
    let run: Vec<Vec<f64>> = (0..n)
        .map(|from| {
            let mut angle = 0.0;
            (1..n)
                .map(|len| {
                    angle += ring[(from + len - 1) % n].angle;
                    if angle > WIDEST_SLICE {
                        return f64::NEG_INFINITY;
                    }
                    distance(&ring, from, len)
                })
                .collect()
        })
        .collect();
    // `best[count][end]`: the largest least distance with the pieces up to
    // `end` in `count` slices, and where the last of them begins
    let most = n / 2;
    let mut found: Option<(usize, f64, Vec<usize>)> = None;
    for first in 0..if open.is_some() { 1 } else { n } {
        let mut best = vec![vec![(f64::NEG_INFINITY, 0); n + 1]; most];
        best[0][0].0 = f64::INFINITY;
        for count in 1..most {
            for end in count..=n {
                for begin in count - 1..end {
                    let Some(&own) = run[(first + begin) % n].get(end - begin - 1) else {
                        continue;
                    };
                    let least = best[count - 1][begin].0.min(own);
                    if least > best[count][end].0 {
                        best[count][end] = (least, begin);
                    }
                }
            }
            let least = best[count][n].0;
            if least < LEAST_WALL_DISTANCE {
                continue;
            }
            if (found.as_ref()).is_none_or(|f| count < f.0 || (count == f.0 && least > f.1)) {
                let mut cuts = vec![n];
                for c in (1..=count).rev() {
                    cuts.push(best[c][cuts[cuts.len() - 1]].1);
                }
                cuts.reverse();
                found = Some((count, least, cuts.iter().map(|x| x + first).collect()));
            }
            break;
        }
    }
    let Some((_, _, cuts)) = found else {
        return corners();
    };
    let slice = |w: &[usize]| (w[0]..w[1]).map(|k| order[k % n]).collect();
    Some(cuts.windows(2).map(slice).collect())
}

/// Polygon prisms, as the prism layers of production dual meshers: the
/// sub-wedges of one layer around one wall vertex (two per wall triangle,
/// see `split_layers`) become one cell, one per smooth sector of the
/// vertex's wall triangles. Every wall layer column then matches the dual
/// cell of its wall vertex instead of six slivers per wall prism. A cell
/// keeps its sub-wedges as its exact prism decomposition (`prism`), so a
/// merged cell that fails the solver rules can be split back. Returns the
/// sub-wedges of every cell, in cell order, and its column (the sector of
/// wall triangles it stands on, the same in every layer). `contact` tells
/// the patches behind which the cells of another zone lie.
fn merge_layer_prisms(
    front: &mut front::Front,
    contact: impl Fn(usize) -> bool,
) -> Vec<(usize, usize)> {
    let wedges: Option<Vec<[usize; 6]>> = front
        .cells
        .iter()
        .map(|c| match c.element {
            Element::Wedge(n) => Some(n),
            _ => None,
        })
        .collect();
    let identity = |front: &front::Front| -> Vec<(usize, usize)> {
        front
            .cells
            .iter()
            .enumerate()
            .map(|(id, c)| match c.element {
                Element::Wedge(_) => (1, usize::MAX - id),
                _ => (0, usize::MAX - id),
            })
            .collect()
    };
    let Some(wedges) = wedges else {
        return identity(front);
    };
    // six sub-wedges per wall prism, the prisms layer after layer in the
    // same wall-triangle order (front::advance)
    let coarse = wedges.len() / 6;
    let layer_of = |k: usize| front.cells[6 * k].layer;
    let per_layer = (0..coarse).take_while(|&k| layer_of(k) == 1).count();
    if wedges.len() % 6 != 0
        || per_layer == 0
        || coarse % per_layer != 0
        || (0..coarse).any(|k| {
            layer_of(k) != k / per_layer + 1
                || (1..6).any(|i| front.cells[6 * k + i].layer != layer_of(k))
        })
    {
        return identity(front);
    }
    // corner j of wall prism k: sub-wedges 2j and 2j + 1 stand on it
    let corners = |k: usize| [0, 1, 2].map(|j| wedges[6 * k + 2 * j][0]);
    let p = &front.points;
    let mut patch = vec![None; per_layer];
    for face in &front.boundary {
        if face.nodes.len() == 3 && face.owner < 6 * per_layer {
            patch[face.owner / 6] = Some(face.patch);
        }
    }
    let triangles: Vec<[usize; 3]> = (0..per_layer).map(corners).collect();
    let sector_of = prism_sectors(p, &triangles, &patch);
    // one cell per (layer, sector), in the order the sub-wedges come
    let mut group_of: HashMap<(usize, usize), usize> = HashMap::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut sectors: Vec<usize> = Vec::new();
    for k in 0..coarse {
        for j in 0..3 {
            let sector = sector_of[3 * (k % per_layer) + j];
            let g = *group_of.entry((layer_of(k), sector)).or_insert_with(|| {
                groups.push(Vec::new());
                sectors.push(sector);
                groups.len() - 1
            });
            groups[g].extend([6 * k + 2 * j, 6 * k + 2 * j + 1]);
        }
    }
    // Where the first-layer prism's centre lies behind one of its wall
    // triangles (a curved wall under a thin first layer), the merged cells
    // would fail the solver rules as exported: that column starts as few
    // slices round its wall vertex as have their centres in front of their
    // own triangles (see the split in `build_volume_dual`, which still
    // checks every cell). Not so at a contact with another zone: there the
    // triangles of a column are no faces of the mesh, the hand-off joins
    // them into the one face the two cells share, and the check judges
    // that face.
    let sliced: HashMap<usize, Vec<Vec<usize>>> = groups
        .iter()
        .zip(&sectors)
        .filter(|(group, _)| {
            front.cells[group[0]].layer == 1 && !patch[group[0] / 6].is_some_and(&contact)
        })
        .filter_map(|(group, &sector)| {
            let pieces: Vec<[usize; 6]> = group.iter().map(|&s| wedges[s]).collect();
            Some((sector, slices(p, &pieces)?))
        })
        .collect();
    if crate::trace_enabled() {
        let slices: usize = sliced.values().map(Vec::len).sum();
        eprintln!(
            "kofl trace: polygon prisms: {} wall columns cut into {slices} slices",
            sliced.len()
        );
    }
    let mut new_id = vec![0; wedges.len()];
    let mut cells = Vec::with_capacity(groups.len());
    let mut parts = Vec::with_capacity(groups.len());
    for (group, sector) in groups.iter().zip(&sectors) {
        let layer = front.cells[group[0]].layer;
        let whole = [(0..group.len()).collect()];
        let slices = sliced.get(sector).map_or(&whole[..], Vec::as_slice);
        for slice in slices {
            let part: Vec<usize> = slice.iter().map(|&k| group[k]).collect();
            let pieces: Vec<[usize; 6]> = part.iter().map(|&s| wedges[s]).collect();
            for &s in &part {
                new_id[s] = cells.len();
            }
            parts.push((pieces.len(), *sector));
            cells.push(prism_cell(p, pieces, layer));
        }
    }
    for face in &mut front.boundary {
        face.owner = new_id[face.owner];
    }
    front.cells = cells;
    parts
}

/// The part of one scaffold tetrahedron nearest one of its vertices: the
/// vertex, three edge midpoints, three face centroids and the centroid.
///
/// A piece has no block of memory of its own: a scaffold of a million
/// tetrahedra has four million of them.
#[derive(Clone, Copy, Default)]
struct Corner {
    /// The three median-dual quadrilaterals towards the other vertices.
    faces: [[u32; 4]; 3],
    /// The scaffold vertex across each of `faces`.
    towards: [u32; 3],
    /// The tetrahedron faces through the vertex (sorted scaffold ids) with
    /// the quadrilateral of the corner piece on each, oriented outward.
    sides: [([u32; 3], [u32; 4]); 3],
    volume: f64,
    /// Mean of the eight corner points, used only to group pieces.
    centre: Vec3,
}

/// The numbers of a piece are kept in 32 bits (176 bytes a piece in place
/// of 320) and read as `usize`, as the points are indexed.
impl Corner {
    fn faces(&self) -> [[usize; 4]; 3] {
        self.faces.map(|f| f.map(|n| n as usize))
    }

    fn towards(&self) -> [usize; 3] {
        self.towards.map(|n| n as usize)
    }

    fn sides(&self) -> [([usize; 3], [usize; 4]); 3] {
        self.sides
            .map(|(key, quad)| (key.map(|n| n as usize), quad.map(|n| n as usize)))
    }

    /// Whether the piece lies on the tetrahedron face `key`.
    fn has_side(&self, key: &[usize; 3]) -> bool {
        self.sides
            .iter()
            .any(|(k, _)| k.iter().zip(key).all(|(&a, &b)| a as usize == b))
    }

    /// The corners of all six quadrilaterals, those of `faces` first.
    fn points(&self) -> impl Iterator<Item = usize> + '_ {
        let sides = self.sides.iter().flat_map(|(_, quad)| quad);
        self.faces
            .iter()
            .flatten()
            .chain(sides)
            .map(|&n| n as usize)
    }

    fn set_face(&mut self, at: usize, quad: [usize; 4], towards: usize) {
        self.faces[at] = quad.map(short);
        self.towards[at] = short(towards);
    }

    fn set_side(&mut self, at: usize, key: [usize; 3], quad: [usize; 4]) {
        self.sides[at] = (key.map(short), quad.map(short));
    }
}

/// A fine boundary triangle, its patch and the scaffold face it lies on.
type Fine = ([usize; 3], usize, [usize; 3]);

/// What surrounds one scaffold vertex: the corner pieces of its
/// tetrahedra and the fine boundary triangles at it.
#[derive(Clone, Copy)]
struct Dual<'a> {
    corners: &'a [Corner],
    boundary: &'a [Fine],
}

/// The corner pieces and fine boundary triangles of every scaffold vertex,
/// those of one vertex side by side: two tables for the whole scaffold,
/// not a list per vertex.
#[derive(Default)]
struct Duals {
    corners: Vec<Corner>,
    /// Where the pieces of each vertex begin in `corners`, and their end.
    first: Vec<usize>,
    boundary: Vec<Fine>,
    /// Where the triangles of each vertex begin in `boundary`, and their end.
    first_fine: Vec<usize>,
}

impl Duals {
    /// Room for the pieces of `tetrahedra` round `nodes` scaffold vertices:
    /// those of a vertex in the order of its tetrahedra.
    fn new(nodes: usize, tetrahedra: &[[usize; 4]]) -> Self {
        let mut first = vec![0usize; nodes + 1];
        for t in tetrahedra {
            for &n in t {
                first[n + 1] += 1;
            }
        }
        for n in 0..nodes {
            first[n + 1] += first[n];
        }
        Self {
            corners: vec![Corner::default(); first[nodes]],
            first,
            boundary: Vec::new(),
            first_fine: vec![0; nodes + 1],
        }
    }

    /// The fine boundary triangles, each with its vertex: those of a
    /// vertex keep their order.
    fn set_boundary(&mut self, fine: &[(usize, Fine)]) {
        let nodes = self.len();
        let mut first = vec![0usize; nodes + 1];
        for &(n, _) in fine {
            first[n + 1] += 1;
        }
        for n in 0..nodes {
            first[n + 1] += first[n];
        }
        let mut next = first.clone();
        let mut boundary = vec![Fine::default(); fine.len()];
        for &(n, f) in fine {
            boundary[next[n]] = f;
            next[n] += 1;
        }
        self.boundary = boundary;
        self.first_fine = first;
    }

    /// The number of scaffold vertices.
    fn len(&self) -> usize {
        self.first.len() - 1
    }

    fn cell(&self, id: usize) -> Dual<'_> {
        Dual {
            corners: &self.corners[self.first[id]..self.first[id + 1]],
            boundary: &self.boundary[self.first_fine[id]..self.first_fine[id + 1]],
        }
    }

    /// The pieces of one vertex to change, with its boundary triangles.
    fn cell_mut(&mut self, id: usize) -> (&mut [Corner], &[Fine]) {
        (
            &mut self.corners[self.first[id]..self.first[id + 1]],
            &self.boundary[self.first_fine[id]..self.first_fine[id + 1]],
        )
    }
}

/// A piece of a tetrahedron keeps at least this share of its volume when
/// its corners move onto the exact wall, or the moves are taken back.
const LIFT_KEEP: f64 = 0.2;

/// Rounds of [`settle_lift`]: each takes back moves beside those the
/// round before took back, until nothing folds.
const LIFT_ROUNDS: usize = 50;

/// Take back the moves of the wall corners ([`WallLift`]) with which a
/// corner piece of a tetrahedron folds or keeps less than [`LIFT_KEEP`] of
/// its volume (a flat tetrahedron under a curved wall has less room than
/// the move), or a sub-wedge of a layer prism that stood before gets a
/// Jacobian that is not positive. A move is taken back for every point it
/// moved (every layer row, both sides of a contact), so the pieces fit as
/// before. Returns the number of surface edges and triangles whose
/// corners stay where they were.
fn settle_lift(
    p: &mut [Vec3],
    tetrahedra: &[[usize; 4]],
    pieces: &[[usize; 4]],
    dual: &Duals,
    wedges: &[Cell],
    lift: &mut Lifted,
) -> usize {
    let folds = |p: &[Vec3], corner: &Corner, boundary: &[Fine]| {
        let mut nodes: Vec<usize> = corner.points().collect();
        nodes.sort_unstable();
        nodes.dedup();
        let centre = nodes.iter().fold(Vec3::ZERO, |s, &n| s + p[n]) / nodes.len() as f64;
        let mut v6 = 0.0;
        let mut add = |face: &[usize]| match verify::face_integral(p, face, centre) {
            Ok((v, _, true)) => {
                v6 += v;
                true
            }
            _ => false,
        };
        let mut ok = corner.faces().iter().all(|f| add(f));
        for (key, quad) in &corner.sides() {
            ok = ok
                && match quad[..] {
                    [v, a, f, b] if boundary.iter().any(|(_, _, k)| k == key) => {
                        add(&[v, a, f]) && add(&[v, f, b])
                    }
                    _ => add(quad),
                };
        }
        !ok || v6 / 6.0 < LIFT_KEEP * corner.volume
    };
    let before = lift.dropped.len();
    // the moved points of a piece
    fn moved<'a>(corner: &'a Corner) -> impl Iterator<Item = usize> + 'a {
        corner.points()
    }
    // the pieces and sub-wedges with a moved corner
    let mut touched: Vec<(usize, usize)> = Vec::new();
    for (t, corners) in tetrahedra.iter().zip(pieces) {
        for (&v, &c) in t.iter().zip(corners) {
            if moved(&dual.cell(v).corners[c]).any(|n| lift.moved.contains_key(&n)) {
                touched.push((v, c));
            }
        }
    }
    let wedged: Vec<[usize; 6]> = wedges
        .iter()
        .filter_map(|cell| match cell.element {
            Element::Wedge(w) if w.iter().any(|n| lift.moved.contains_key(n)) => Some(w),
            _ => None,
        })
        .collect();
    let mut pieces_left: Vec<usize> = (0..touched.len()).collect();
    let mut wedges_left: Vec<usize> = (0..wedged.len()).collect();
    for _ in 0..LIFT_ROUNDS {
        let mut drop: HashSet<LiftKey> = HashSet::new();
        for &i in &pieces_left {
            let (v, c) = touched[i];
            let corner = &dual.cell(v).corners[c];
            if folds(p, corner, dual.cell(v).boundary) {
                drop.extend(moved(corner).filter_map(|n| lift.moved.get(&n).map(|m| m.1)));
            }
        }
        for &i in &wedges_left {
            let w = wedged[i];
            if verify::wedge(w.map(|n| p[n])).0 > 0.0 {
                continue;
            }
            let flat = w.map(|n| p[n] - lift.moved.get(&n).map_or(Vec3::ZERO, |m| m.0));
            if verify::wedge(flat).0 > 0.0 {
                drop.extend(w.iter().filter_map(|n| lift.moved.get(n).map(|m| m.1)));
            }
        }
        if drop.is_empty() {
            break;
        }
        // only what has a corner that goes back is looked at again
        let goes = |n: &usize| lift.moved.get(n).is_some_and(|m| drop.contains(&m.1));
        pieces_left = (0..touched.len())
            .filter(|&i| {
                let (v, c) = touched[i];
                moved(&dual.cell(v).corners[c]).any(|n| goes(&n))
            })
            .collect();
        wedges_left = (0..wedged.len())
            .filter(|&i| wedged[i].iter().any(goes))
            .collect();
        lift.moved.retain(|&n, (d, key)| {
            let back = drop.contains(key);
            if back {
                p[n] = p[n] - *d;
            }
            !back
        });
        lift.dropped.extend(drop);
    }
    lift.dropped.len() - before
}

/// What the corners moved onto the exact wall ([`WallLift`]) add to the
/// volume inside `surface` and to the areas of its patches: every surface
/// triangle with a moved corner counts as its six fine triangles (as in
/// [`Subdivision::split`]) instead of its flat self. On a planar patch
/// with layer rows at its rim (a port) the boundary faces are other
/// pieces of the same plane region, whose outline the moved midpoints of
/// the rim edges draw.
fn surface_change(
    surface: &ClosedSurface,
    patches: &[usize],
    p: &[Vec3],
    lift: &Lifted,
) -> verify::SurfaceChange {
    let ids = patches.iter().copied().max().unwrap_or(0).max(WALL);
    let mut change = verify::SurfaceChange {
        volume: 0.0,
        areas: vec![0.0; ids],
    };
    let Some(&origin) = surface.vertices().first() else {
        return change;
    };
    for (facet, &patch) in surface.facets().iter().zip(patches) {
        let t = facet.triangle.vertices;
        let f = lift.face(t).map(|l| l.0);
        let m = [0, 1, 2].map(|j| lift.edge([t[j], t[(j + 1) % 3]]).map(|l| l.0));
        if f.is_none() && m.iter().all(Option::is_none) {
            continue;
        }
        let x = t.map(|v| p[v] - origin);
        let centre = (x[0] + x[1] + x[2]) / 3.0 + f.unwrap_or(Vec3::ZERO);
        let mid = [0, 1, 2].map(|j| (x[j] + x[(j + 1) % 3]) * 0.5 + m[j].unwrap_or(Vec3::ZERO));
        let flat = (x[1] - x[0]).cross(x[2] - x[0]);
        let (mut v6, mut area) = (-x[0].dot(flat), -0.5 * flat.length());
        for j in 0..3 {
            for [a, b, c] in [[x[j], mid[j], centre], [x[j], centre, mid[(j + 2) % 3]]] {
                let n = (b - a).cross(c - a);
                v6 += a.dot(n);
                area += 0.5 * n.length();
            }
        }
        change.volume += v6 / 6.0;
        if let Some(a) = change.areas.get_mut(patch.wrapping_sub(1)) {
            *a += area;
        }
    }
    change
}

/// The volume inside the faces of one corner piece: its three dual
/// quadrilaterals and its three quadrilaterals on the tetrahedron's
/// faces, or, on a face of the boundary, the two fine boundary triangles
/// there (they meet along the line from the vertex to the face's centre).
/// Integrated as the checks of the finished cells integrate them.
fn piece_volume(p: &[Vec3], corner: &Corner, boundary: &[Fine]) -> Result<f64, &'static str> {
    let mut v6 = 0.0;
    let mut add = |face: &[usize]| -> Result<(), &'static str> {
        v6 += verify::face_integral(p, face, corner.centre)?.0;
        Ok(())
    };
    for face in &corner.faces() {
        add(face)?;
    }
    for (key, quad) in &corner.sides() {
        if let ([v, a, f, b], true) = (quad[..].try_into().unwrap_or([0; 4]), quad.len() == 4)
            && boundary.iter().any(|(_, _, k)| k == key)
        {
            add(&[v, a, f])?;
            add(&[v, f, b])?;
        } else {
            add(quad)?;
        }
    }
    Ok(v6 / 6.0)
}

/// The faces of the cell made of the corner pieces in `group`: their dual
/// quadrilaterals, the boundary triangles on their tetrahedra, and the corner
/// quadrilaterals on tetrahedron faces shared with a piece outside the group.
/// Also returns the faces through the vertex and the boundary triangles used.
fn part_faces(cell: &Dual<'_>, group: &[usize]) -> (verify::Rings, Vec<[usize; 3]>, Vec<usize>) {
    let owns = |key: &[usize; 3]| group.iter().any(|&c| cell.corners[c].has_side(key));
    // the rings one after the other in one block: a part is built and
    // judged many times while a cell is split
    let mut faces = verify::Rings::default();
    let mut planes = Vec::new();
    for &c in group {
        let corner = &cell.corners[c];
        for f in &corner.faces() {
            faces.push(f);
        }
        for (key, quad) in &corner.sides() {
            let inside = group
                .iter()
                .any(|&o| o != c && cell.corners[o].has_side(key));
            let on_boundary = cell.boundary.iter().any(|(_, _, k)| k == key);
            if !inside && !on_boundary {
                faces.push(quad);
                planes.push([quad[0], quad[1], quad[3]]);
            }
        }
    }
    let mut used = Vec::new();
    for (i, (nodes, _, key)) in cell.boundary.iter().enumerate() {
        if owns(key) {
            faces.push(nodes);
            planes.push(*nodes);
            used.push(i);
        }
    }
    (faces, planes, used)
}

/// Centroid of a closed shell, integrated over a fan from each face's vertex
/// mean as FoehnCraft and the hand-off checks do.
fn shell_centroid<'a>(points: &[Vec3], faces: impl Iterator<Item = &'a [usize]>) -> Vec3 {
    let mut faces = faces.peekable();
    let Some(&first) = faces.peek().and_then(|f| f.first()) else {
        return Vec3::ZERO;
    };
    let origin = points[first];
    let mut v6 = 0.;
    let mut moment = Vec3::ZERO;
    for ring in faces {
        let c = mean(points, ring) - origin;
        for (k, &a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            let (pa, pb) = (points[a] - origin, points[b] - origin);
            let t6 = c.dot(pa.cross(pb));
            v6 += t6;
            moment = moment + (c + pa + pb) * (t6 / 4.);
        }
    }
    origin + moment * (1. / v6)
}

/// Faces between a part and a wall prism whose area vector does not point
/// from the part's centroid towards the prism's (S·d ≤ 0).
fn wall_inversions(
    p: &[Vec3],
    cell: &Dual<'_>,
    group: &[usize],
    wall: &dyn Fn(&[usize; 3]) -> Option<Vec3>,
) -> usize {
    let (faces, _, used) = part_faces(cell, group);
    let centre = shell_centroid(p, faces.iter());
    used.iter()
        .filter(|&&i| {
            let nodes = cell.boundary[i].0;
            wall(&nodes).is_some_and(|prism| {
                let [a, b, c] = nodes.map(|n| p[n]);
                (b - a).cross(c - a).dot(prism - centre) <= 0.
            })
        })
        .count()
}

/// A median-dual cell of a solid round an edge of its contact with another
/// solid (`sides`, see [`Scaffold::crease_sides`]) shares its faces on both
/// planes of the contact with one cell across, and the hand-off joins them
/// into one bent polygon, which a solver takes as a fan that cuts the edge
/// off: the contact and the convex solid come out too small. Split the
/// cell on the reentrant side like [`split_reentrant`], one part per plane
/// of the contact. Kept only where every part is a connected, manifold
/// shell.
fn split_crease(
    p: &[Vec3],
    site: usize,
    cell: &Dual<'_>,
    sides: &[usize],
    weld: &[usize],
) -> Vec<Vec<usize>> {
    let all: Vec<usize> = (0..cell.corners.len()).collect();
    let mut planes: Vec<Vec3> = Vec::new();
    for (nodes, tag, _) in cell.boundary {
        if !sides.contains(tag) {
            continue;
        }
        let [a, b, c] = nodes.map(|n| p[n]);
        let normal = (b - a).cross(c - a);
        let inward = normal * (-1. / normal.length());
        if !planes.iter().any(|n| n.dot(inward) > SPLIT_FEATURE_COS) {
            planes.push(inward);
        }
    }
    if planes.len() < 2 {
        return vec![all];
    }
    // the reentrant side: a piece of the cell lies behind one of the planes
    let reach = (cell.corners.iter())
        .map(|c| (c.centre - p[site]).length())
        .fold(0.0, f64::max);
    let behind = (cell.corners.iter()).any(|c| {
        planes
            .iter()
            .any(|n| (c.centre - p[site]).dot(*n) < -1e-9 * reach)
    });
    if !behind {
        return vec![all];
    }
    let mut groups = vec![Vec::new(); planes.len()];
    for (c, corner) in cell.corners.iter().enumerate() {
        let r = corner.centre - p[site];
        let mut best = 0;
        for (k, n) in planes.iter().enumerate() {
            if r.dot(*n) > r.dot(planes[best]) {
                best = k;
            }
        }
        groups[best].push(c);
    }
    let mut parts = connected_parts(cell, groups);
    parts.sort();
    if parts.len() < 2
        || !parts
            .iter()
            .all(|part| manifold(cell, part) && welded_disks(cell, part, weld))
    {
        return vec![all];
    }
    parts
}

/// Feature angle that separates the wall planes of a split dual cell.
const SPLIT_FEATURE_COS: f64 = 0.866_025_403_784_438_6; // cos 30°

/// A median-dual cell around a vertex on a reentrant wall edge is L-shaped:
/// its centroid lies behind the wall planes next to the vertex, so the faces
/// to the wall prisms there point the wrong way (S·d ≤ 0, FoehnCraft calls
/// them inverted). Split such a cell along scaffold faces through the vertex,
/// one part per wall plane: each corner piece joins the plane it stands
/// farthest in front of. The split is kept only where it removes inversions
/// and every part is a connected, manifold shell.
fn split_reentrant(
    p: &[Vec3],
    site: usize,
    cell: &Dual<'_>,
    wall: &dyn Fn(&[usize; 3]) -> Option<Vec3>,
    weld: &[usize],
) -> Vec<Vec<usize>> {
    let all: Vec<usize> = (0..cell.corners.len()).collect();
    let before = wall_inversions(p, cell, &all, wall);
    if before == 0 {
        return vec![all];
    }
    let mut planes: Vec<Vec3> = Vec::new();
    for (nodes, _, _) in cell.boundary {
        let [a, b, c] = nodes.map(|n| p[n]);
        let normal = (b - a).cross(c - a);
        let inward = normal * (-1. / normal.length());
        if !planes.iter().any(|n| n.dot(inward) > SPLIT_FEATURE_COS) {
            planes.push(inward);
        }
    }
    if planes.len() < 2 {
        return vec![all];
    }
    let mut groups = vec![Vec::new(); planes.len()];
    for (c, corner) in cell.corners.iter().enumerate() {
        let r = corner.centre - p[site];
        let mut best = 0;
        for (k, n) in planes.iter().enumerate() {
            if r.dot(*n) > r.dot(planes[best]) {
                best = k;
            }
        }
        groups[best].push(c);
    }
    let mut parts = connected_parts(cell, groups);
    parts.sort();
    if parts.len() < 2
        || !parts
            .iter()
            .all(|part| manifold(cell, part) && welded_disks(cell, part, weld))
    {
        return vec![all];
    }
    let after: usize = parts
        .iter()
        .map(|part| wall_inversions(p, cell, part, wall))
        .sum();
    if after < before { parts } else { vec![all] }
}

/// The corner pieces of each group in connected parts: pieces join through
/// shared tetrahedron faces.
fn connected_parts(cell: &Dual<'_>, groups: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    let mut parts = Vec::new();
    for group in groups {
        let mut left = group;
        while let Some(seed) = left.pop() {
            let mut part = vec![seed];
            let mut i = 0;
            while i < part.len() {
                let keys = cell.corners[part[i]].sides().map(|(k, _)| k);
                let (join, rest): (Vec<usize>, Vec<usize>) = left
                    .iter()
                    .partition(|&&o| keys.iter().any(|k| cell.corners[o].has_side(k)));
                part.extend(join);
                left = rest;
                i += 1;
            }
            part.sort_unstable();
            parts.push(part);
        }
    }
    parts
}

/// Whether the cell made of the pieces `part` is a closed, consistently
/// oriented, manifold shell.
fn manifold(cell: &Dual<'_>, part: &[usize]) -> bool {
    let (faces, _, _) = part_faces(cell, part);
    let mut edges = HashMap::<(usize, usize), (i32, usize)>::new();
    for f in faces.iter() {
        for (k, &a) in f.iter().enumerate() {
            let b = f[(k + 1) % f.len()];
            let e = edges.entry((a.min(b), a.max(b))).or_default();
            e.0 += if a < b { 1 } else { -1 };
            e.1 += 1;
        }
    }
    edges.values().all(|&(s, u)| s == 0 && u == 2)
}

/// The dual cell of a node on a free edge of a zero-thickness shell wraps
/// round the edge, so its centroid lies near the shell plane and its faces
/// on the shell are seen almost edge-on (non-orthogonality near 90°).
/// Split it into the pieces in front of the shell plane and those behind
/// (`normal` points to the front), so each part sits on one side as a wall
/// cell does; the faces between the parts lie on the scaffold faces
/// through the node, around the plane beyond the edge. Kept only where
/// every part is a closed manifold shell.
fn split_shell_edge(
    p: &[Vec3],
    site: usize,
    cell: &Dual<'_>,
    normal: Vec3,
    weld: &[usize],
) -> Vec<Vec<usize>> {
    let all: Vec<usize> = (0..cell.corners.len()).collect();
    let mut groups = vec![Vec::new(), Vec::new()];
    for (c, corner) in cell.corners.iter().enumerate() {
        groups[usize::from((corner.centre - p[site]).dot(normal) <= 0.)].push(c);
    }
    if groups.iter().any(|g| g.is_empty()) {
        return vec![all];
    }
    let mut parts = connected_parts(cell, groups);
    parts.sort();
    if parts.len() < 2
        || !parts
            .iter()
            .all(|part| manifold(cell, part) && welded_disks(cell, part, weld))
    {
        return vec![all];
    }
    parts
}

/// Whether the faces of the part `group` on each welded side (see
/// [`Scaffold::weld_sides`]) form one disk: a single loop of boundary
/// edges, without a pinch.
fn welded_disks(cell: &Dual<'_>, group: &[usize], weld: &[usize]) -> bool {
    weld.iter().all(|&tag| {
        let rings: Vec<Vec<usize>> = cell
            .boundary
            .iter()
            .filter(|(_, t, key)| *t == tag && group.iter().any(|&c| cell.corners[c].has_side(key)))
            .map(|(nodes, _, _)| nodes.to_vec())
            .collect();
        let refs: Vec<&Vec<usize>> = rings.iter().collect();
        super::voronoi_core::one_loop(&refs)
    })
}

/// Splits a part that breaks the solver rules (verify::Shell::valid: closed,
/// positive volume, every face pyramid on the centroid positive) into parts
/// that keep them. Each corner piece is convex (the intersection of the
/// half-spaces where its vertex's barycentric coordinate is the largest),
/// so a single piece always passes. Parts grow greedily from the largest
/// remaining piece over pieces that share a tetrahedron face with them,
/// as long as the union still passes: the local split-and-keep fallback
/// of production meshers (research/robust-polyhedral-meshing).
fn split_invalid(
    p: &[Vec3],
    cell: &Dual<'_>,
    part: Vec<usize>,
    earlier: &[Vec<usize>],
    split_quads: &HashMap<[usize; 4], usize>,
    limit: Option<f64>,
    weld: &[usize],
) -> Vec<Vec<usize>> {
    let mut parts: Vec<Vec<usize>> = earlier.to_vec();
    // The part as the solver sees it after the hand-off: the faces it shares
    // with one neighbour merged into one polygon. Neighbours: the unsplit
    // dual cell across (`towards`), a part split before (`split_quads`),
    // a part of this cell made before (`done`) and the rest of this cell.
    let valid = |group: &[usize], done: &[Vec<usize>]| {
        let mut groups: HashMap<(u8, usize), Vec<[usize; 4]>> = HashMap::new();
        let mut single: Vec<Vec<usize>> = Vec::new();
        for &c in group {
            let corner = &cell.corners[c];
            for (f, across) in corner.faces().into_iter().zip(corner.towards()) {
                let key = match split_quads.get(&quad_key(&f)) {
                    Some(&owner) => (0, owner),
                    None => (1, across),
                };
                groups.entry(key).or_default().push(f);
            }
            for (key, quad) in &corner.sides() {
                let shares = |o: usize| cell.corners[o].has_side(key);
                if group.iter().any(|&o| o != c && shares(o))
                    || cell.boundary.iter().any(|(_, _, k)| k == key)
                {
                    continue;
                }
                let to = done.iter().position(|d| d.iter().any(|&o| shares(o)));
                groups
                    .entry(to.map_or((3, 0), |j| (2, j)))
                    .or_default()
                    .push(*quad);
            }
        }
        for (nodes, _, key) in cell.boundary {
            if group.iter().any(|&c| cell.corners[c].has_side(key)) {
                single.push(nodes.to_vec());
            }
        }
        for rings in groups.values() {
            match verify::merge_rings(rings) {
                Some(ring) => single.push(ring),
                None => single.extend(rings.iter().map(|r| r.to_vec())),
            }
        }
        verify::cell_shell(p, &single).valid()
    };
    let touches = |a: usize, b: usize| {
        cell.corners[a]
            .sides()
            .iter()
            .any(|(k, _)| cell.corners[b].has_side(k))
    };
    // A solver takes one face between two cells, so the faces a part shares
    // with each neighbouring cell must tile one disk: with an unsplit dual
    // cell (the scaffold vertex across, `towards`), with a
    // part of a dual cell split before (`split_quads`) and with each part of
    // this cell made before it. A single piece always does: its three side
    // quadrilaterals share its vertex, and its three dual quadrilaterals
    // face three different vertices.
    let simple = |group: &[usize], done: &[Vec<usize>]| {
        let mut by_edge: HashMap<(bool, usize), Vec<[usize; 4]>> = HashMap::new();
        for &c in group {
            let corner = &cell.corners[c];
            for (f, across) in corner.faces().into_iter().zip(corner.towards()) {
                let key = match split_quads.get(&quad_key(&f)) {
                    Some(&owner) => (true, owner),
                    None => (false, across),
                };
                by_edge.entry(key).or_default().push(f);
            }
        }
        by_edge
            .values()
            .all(|rings| super::voronoi_core::one_loop(rings))
            && welded_disks(cell, group, weld)
            && done.iter().all(|other| {
                let shared: Vec<[usize; 4]> = group
                    .iter()
                    .flat_map(|&c| cell.corners[c].sides())
                    .filter(|(k, _)| other.iter().any(|&o| cell.corners[o].has_side(k)))
                    .map(|(_, quad)| quad)
                    .collect();
                super::voronoi_core::one_loop(&shared)
            })
    };
    // `limit`: a part that passes on its own but fails on the exported mesh
    // (against a neighbour) is split again into parts of at most this volume.
    if limit.is_none() && valid(&part, earlier) && simple(&part, earlier) {
        return vec![part];
    }
    let volume = |group: &[usize]| group.iter().map(|&c| cell.corners[c].volume).sum::<f64>();
    let mut left = part;
    left.sort_by(|&a, &b| {
        cell.corners[b]
            .volume
            .total_cmp(&cell.corners[a].volume)
            .then(a.cmp(&b))
    });
    while !left.is_empty() {
        let mut group = vec![left.remove(0)];
        loop {
            let next = left.iter().position(|&c| {
                group.iter().any(|&g| touches(g, c)) && {
                    let mut trial = group.clone();
                    trial.push(c);
                    limit.is_none_or(|l| volume(&trial) <= l)
                        && valid(&trial, &parts)
                        && simple(&trial, &parts)
                }
            });
            match next {
                Some(i) => group.push(left.remove(i)),
                None => break,
            }
        }
        group.sort_unstable();
        parts.push(group);
    }
    parts.split_off(earlier.len())
}

/// The cell made of the corner pieces `group` of a dual cell, and its
/// boundary faces (the walls only when no layers cover them).
fn build_part(
    p: &[Vec3],
    cell: &Dual<'_>,
    group: &[usize],
    site: usize,
    layered: bool,
    owner: usize,
) -> (Cell, Vec<BoundaryFace>) {
    let (faces, planes, used) = part_faces(cell, group);
    let part_volume: f64 = group.iter().map(|&c| cell.corners[c].volume).sum();
    let mut boundary = Vec::new();
    for i in used {
        let (nodes, patch, _) = cell.boundary[i];
        if !is_wall(patch) || !layered {
            boundary.push(BoundaryFace {
                nodes: nodes.to_vec(),
                patch,
                owner,
            });
        }
    }
    let witness = if planes.is_empty() {
        p[site]
    } else {
        strict_witness(p, p[site], &faces, &planes, part_volume)
    };
    // a site at a reflex corner of its part has no strict kernel point
    // next to it (the inward step is cut to nothing): take the mean of the
    // part's nodes when every face (fanned from its first node) sees it
    let witness = if faces.iter().flatten().any(|&v| p[v] == witness) {
        let mut nodes: Vec<usize> = faces.iter().flatten().copied().collect();
        nodes.sort_unstable();
        nodes.dedup();
        let mean = nodes.iter().fold(Vec3::ZERO, |s, &v| s + p[v]) / nodes.len() as f64;
        let sees = faces.iter().all(|f| {
            (1..f.len() - 1).all(|k| {
                let (a, b, c) = (p[f[0]], p[f[k]], p[f[k + 1]]);
                (b - a).cross(c - a).dot(mean - a) < 0.0
            })
        });
        if sees { mean } else { witness }
    } else {
        witness
    };
    // Where the witness stays at the site and the site is a corner of the
    // part (a part of a split cell that its node mean does not see whole),
    // the part is still the cone of its other faces over the site, every
    // corner piece having the site as a corner: the Gmsh export fans it
    // from that node instead of a new point at the same place.
    let apex = (witness == p[site] && faces.iter().flatten().any(|&v| v == site)).then_some(site);
    let built = Cell {
        element: Element::Polyhedron(Box::new(Polyhedron::with_faces(
            faces.iter().collect(),
            witness,
            apex,
            part_volume,
        ))),
        layer: 0,
        region: 0,
    };
    (built, boundary)
}

/// The quadrilateral of a corner piece on the face of its tetrahedron
/// through its vertex `v` and the vertices `x` and `y`: the vertex, the
/// middle `ma` of edge vx, the point `f` of the face and the middle `mb` of
/// edge vy, wound to face out of the tetrahedron, away from its fourth
/// vertex `z`. The winding is read from the corners of the tetrahedron:
/// the middle of a wall edge is moved onto the exact wall
/// ([`WallLift`]), and over a flat tetrahedron a moved middle can lie on
/// the other side of the face, which turned the quadrilateral inwards and
/// left the part of a split cell that has it as a face not closed.
fn corner_side(p: &[Vec3], [v, x, y, z]: [usize; 4], [ma, f, mb]: [usize; 3]) -> [usize; 4] {
    if (p[x] - p[v]).cross(p[y] - p[v]).dot(p[z] - p[v]) > 0. {
        [v, mb, f, ma]
    } else {
        [v, ma, f, mb]
    }
}

/// A quadrilateral's nodes, sorted: the same key from both sides.
fn quad_key(f: &[usize]) -> [usize; 4] {
    let mut k = [f[0], f[1], f[2], f[3]];
    k.sort_unstable();
    k
}

/// A point strictly inside a boundary cell that sees every face: a short
/// step from the vertex into the cell, in front of every face through the
/// vertex (`planes`, oriented outward), and halfway to the nearest other face.
fn strict_witness(
    p: &[Vec3],
    site: Vec3,
    faces: &verify::Rings,
    planes: &[[usize; 3]],
    volume: f64,
) -> Vec3 {
    let unit = |[a, b, c]: [usize; 3]| {
        let n = (p[b] - p[a]).cross(p[c] - p[a]);
        n / n.length()
    };
    let mut direction = planes.iter().fold(Vec3::ZERO, |s, &f| s - unit(f));
    // A sufficiently short inward step preserves strict visibility of every
    // internal dual face, even in a slender boundary tetrahedron.
    for _ in 0..32 {
        let mut valid = true;
        for &face in planes {
            let n = unit(face);
            if direction.dot(n) > -0.01 {
                direction = direction - n * (direction.dot(n) + 0.02);
                valid = false;
            }
        }
        if valid {
            break;
        }
    }
    let mut distance = volume.cbrt() * 0.1;
    let direction = direction / direction.length();
    for face in faces.iter() {
        let a = p[face[0]];
        let n = (p[face[1]] - a).cross(p[face[2]] - a);
        if n.dot(direction) > 0. {
            distance = distance.min(n.dot(a - site) / n.dot(direction) * 0.5);
        }
    }
    site + direction * distance
}

/// Extend the prescribed wall displacement through the scaffold. Weighting by
/// inverse squared edge length lets close neighbours track the same wall motion.
fn offset_interior(
    scaffold: &Scaffold,
    surface_ids: &BTreeMap<usize, usize>,
    front: &front::Front,
) -> Result<Vec<Vec3>, String> {
    let mut neighbors = vec![Vec::new(); scaffold.points.len()];
    for t in &scaffold.tetrahedra {
        for i in 0..4 {
            for j in i + 1..4 {
                neighbors[t[i]].push(t[j]);
                neighbors[t[j]].push(t[i]);
            }
        }
    }
    let mut displacement = vec![Vec3::ZERO; scaffold.points.len()];
    for (&id, &v) in surface_ids {
        displacement[id] = front.points[front.inner[v]] - scaffold.points[id];
    }
    // the shell of a hex core stays where the cubes are
    let mut pinned = vec![false; scaffold.points.len()];
    for &(t, tag) in &scaffold.boundary {
        if is_hex(tag) {
            for n in t {
                pinned[n] = true;
            }
        }
    }
    let mut stencils = Vec::new();
    for (i, adj) in neighbors.iter_mut().enumerate() {
        if surface_ids.contains_key(&i) || pinned[i] {
            continue;
        }
        adj.sort_unstable();
        adj.dedup();
        let mut row = Vec::new();
        let mut total = 0.;
        for &j in adj.iter() {
            let d = scaffold.points[i] - scaffold.points[j];
            let weight = 1. / d.dot(d);
            row.push((j, weight));
            total += weight;
        }
        if !total.is_finite() || total <= 0. {
            return Err("degenerate scaffold node neighbourhood".into());
        }
        for (_, w) in &mut row {
            *w /= total;
        }
        stencils.push((i, row));
    }
    for _ in 0..100 {
        let mut step = 0.0_f64;
        for (i, row) in &stencils {
            let d = row
                .iter()
                .fold(Vec3::ZERO, |a, &(j, w)| a + displacement[j] * w);
            step = step.max((displacement[*i] - d).max_abs_component());
            displacement[*i] = d;
        }
        if step <= f64::EPSILON {
            break;
        }
    }
    hold_back_interior(scaffold, &stencils, &mut displacement);
    Ok(displacement)
}

/// Passes of [`hold_back_interior`].
const HOLD_BACK_PASSES: usize = 8;

/// Shorten the offset of interior scaffold nodes that turn a tetrahedron
/// over. The interior offset blends the wall offsets around a node, so a
/// node near a wall where the layers have yielded (a box edge next to a
/// cap) can still move with the full layers a few tetrahedra away and turn
/// a sliver over that squeezing the wall next to it never repairs; the
/// outcome then hangs on the last bits of the scaffold (it failed on macOS
/// only). Each interior corner of a tetrahedron that keeps less than
/// `OFFSET_KEEP` of its volume takes the longest share of its offset in
/// 1/2, 1/4, ..., 1/256, 0 that keeps every tetrahedron around it valid, if
/// there is one; the rest is left to the wall squeeze in `prepare_within`.
/// Deterministic, so `map_scaffold` repeats it exactly.
fn hold_back_interior(
    scaffold: &Scaffold,
    stencils: &[(usize, Vec<(usize, f64)>)],
    displacement: &mut [Vec3],
) {
    let interior: HashSet<usize> = stencils.iter().map(|(i, _)| *i).collect();
    let mut incident = vec![Vec::new(); scaffold.points.len()];
    for (index, t) in scaffold.tetrahedra.iter().enumerate() {
        for &n in t {
            if interior.contains(&n) {
                incident[n].push(index);
            }
        }
    }
    let valid = |index: usize, displacement: &[Vec3]| {
        let t = scaffold.tetrahedra[index];
        let [a, b, c, d] = t.map(|n| scaffold.points[n]);
        let [e, f, g, h] = t.map(|n| scaffold.points[n] + displacement[n]);
        let before = (b - a).cross(c - a).dot(d - a);
        let after = (f - e).cross(g - e).dot(h - e);
        after.is_finite() && after > OFFSET_KEEP * before
    };
    for _ in 0..HOLD_BACK_PASSES {
        let mut changed = false;
        for (index, t) in scaffold.tetrahedra.iter().enumerate() {
            if valid(index, displacement) {
                continue;
            }
            for &n in t {
                if !interior.contains(&n) || valid(index, displacement) {
                    continue;
                }
                let full = displacement[n];
                let mut share = 1.0;
                let mut found = false;
                for _ in 0..8 {
                    share *= 0.5;
                    displacement[n] = full * share;
                    if incident[n].iter().all(|&i| valid(i, displacement)) {
                        found = true;
                        break;
                    }
                }
                if !found {
                    displacement[n] = Vec3::ZERO;
                    found = incident[n].iter().all(|&i| valid(i, displacement));
                }
                if found {
                    changed = true;
                } else {
                    displacement[n] = full;
                }
            }
        }
        if !changed {
            break;
        }
    }
}

// Interior scaffold vertices locate the dual cells, but only their surrounding
// midpoints and centroids belong to the final mesh connectivity.
pub(super) fn compact_points(
    points: &mut Vec<Vec3>,
    cells: &mut [Cell],
    boundary: &mut [BoundaryFace],
) {
    let mut ids = vec![usize::MAX; points.len()];
    for cell in cells.iter() {
        for &i in cell.element.nodes() {
            ids[i] = 0;
        }
    }
    let mut next = 0;
    for id in &mut ids {
        if *id == 0 {
            *id = next;
            next += 1;
        }
    }
    let mut cursor = 0;
    points.retain(|_| {
        let keep = ids[cursor] != usize::MAX;
        cursor += 1;
        keep
    });
    for cell in cells {
        match &mut cell.element {
            Element::Polyhedron(p) => {
                for n in &mut p.nodes {
                    *n = ids[*n];
                }
                p.faces.renumber(|n| ids[n]);
                p.cone_apex = p.cone_apex.map(|v| ids[v]);
                for w in p.prism.iter_mut().flatten() {
                    *w = w.map(|v| ids[v]);
                }
            }
            Element::Wedge(n) => *n = n.map(|v| ids[v]),
            Element::Tet(n) => *n = n.map(|v| ids[v]),
        }
    }
    for n in boundary.iter_mut().flat_map(|f| &mut f.nodes) {
        *n = ids[*n];
    }
}

pub(super) struct Prepared {
    pub surface: ClosedSurface,
    /// Patch tag (1 inlet, 2 outlet, 3 walls) of every scaffold boundary
    /// triangle, in scaffold order; the surface facets keep that order.
    pub patches: Vec<usize>,
    pub front: front::Front,
    /// Scaffold node id to surface vertex id for boundary nodes.
    pub surface_ids: BTreeMap<usize, usize>,
}

/// What [`crack_shells`] did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CrackStats {
    /// Shell triangles, now a boundary face on each side.
    pub shell_triangles: usize,
    /// Nodes given a copy (one per extra side).
    pub copies: usize,
    /// Shell nodes kept single: on free edges, where the fluid wraps round.
    pub single_nodes: usize,
}

/// Crack the scaffold along its zero-thickness shells (SHL-01, SHL-02):
/// every shell node gets one copy per connected set of its tetrahedra
/// (connected through faces that are not shell faces), so a node inside a
/// shell or on its line on the wall gets one copy per side, and a node on a
/// free edge, where the fluid wraps round the edge, stays single. Every
/// shell triangle becomes two boundary faces, oriented out of the fluid on
/// each side: `sides[k].0` for the side its normal points into (the
/// shell's name), `sides[k].1` for the other (`<name>_back`). The copies
/// are listed in `twins`.
pub fn crack_shells(
    mut scaffold: Scaffold,
    sides: &[(usize, usize)],
) -> Result<(Scaffold, CrackStats), String> {
    let mut stats = CrackStats::default();
    if scaffold.shells.is_empty() {
        return Ok((scaffold, stats));
    }
    let p = &scaffold.points;
    let mut shell_face: HashMap<[usize; 3], usize> = HashMap::new();
    for (i, (t, k)) in scaffold.shells.iter().enumerate() {
        if *k >= sides.len() || t.iter().any(|&v| v >= p.len()) {
            return Err("invalid shell triangle".into());
        }
        if shell_face.insert(sorted(*t), i).is_some() {
            return Err("a shell triangle is given twice".into());
        }
    }
    let on_shell: std::collections::BTreeSet<usize> =
        scaffold.shells.iter().flat_map(|(t, _)| *t).collect();
    // the two tetrahedra on each shell triangle: [front, back]
    let mut owners = vec![[usize::MAX; 2]; scaffold.shells.len()];
    let mut star: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut faces: HashMap<[usize; 3], Vec<usize>> = HashMap::new();
    for (ti, tet) in scaffold.tetrahedra.iter().enumerate() {
        if !tet.iter().any(|v| on_shell.contains(v)) {
            continue;
        }
        for &v in tet {
            if on_shell.contains(&v) {
                star.entry(v).or_default().push(ti);
            }
        }
        for o in 0..4 {
            let face = sorted(std::array::from_fn(|k| tet[(o + 1 + k) % 4]));
            if !face.iter().any(|v| on_shell.contains(v)) {
                continue;
            }
            faces.entry(face).or_default().push(ti);
            if let Some(&i) = shell_face.get(&face) {
                let [a, b, c] = scaffold.shells[i].0.map(|v| p[v]);
                let normal = (b - a).cross(c - a);
                let side = usize::from((p[tet[o]] - a).dot(normal) <= 0.0);
                if owners[i][side] != usize::MAX {
                    return Err(format!("shell triangle {i} has two tetrahedra on one side"));
                }
                owners[i][side] = ti;
            }
        }
    }
    if let Some(i) = owners.iter().position(|o| o.contains(&usize::MAX)) {
        return Err(format!(
            "shell triangle {i} is not inside the fluid (a tetrahedron on one side only)"
        ));
    }
    // one copy per extra connected set of tetrahedra around each node
    let mut copy: HashMap<(usize, usize), usize> = HashMap::new();
    let mut points = scaffold.points.clone();
    for &v in &on_shell {
        let tets = &star[&v];
        let mut parent: HashMap<usize, usize> = tets.iter().map(|&t| (t, t)).collect();
        fn root(parent: &mut HashMap<usize, usize>, mut t: usize) -> usize {
            while parent[&t] != t {
                let up = parent[&parent[&t]];
                parent.insert(t, up);
                t = up;
            }
            t
        }
        for &t in tets {
            let tet = scaffold.tetrahedra[t];
            for o in 0..4 {
                let face = sorted(std::array::from_fn(|k| tet[(o + 1 + k) % 4]));
                if !face.contains(&v) || shell_face.contains_key(&face) {
                    continue;
                }
                for &n in &faces[&face] {
                    if n != t {
                        let (x, y) = (root(&mut parent, t), root(&mut parent, n));
                        parent.insert(x.max(y), x.min(y));
                    }
                }
            }
        }
        let mut sets: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
        for &t in tets {
            let r = root(&mut parent, t);
            sets.entry(r).or_default().push(t);
        }
        if sets.len() == 1 {
            stats.single_nodes += 1;
            continue;
        }
        for group in sets.into_values().skip(1) {
            let id = points.len();
            points.push(points[v]);
            scaffold.twins.push((id, v));
            if !scaffold.lift.is_empty() {
                let original = scaffold.lift.copies.get(&v).copied().unwrap_or(v);
                scaffold.lift.copies.insert(id, original);
            }
            stats.copies += 1;
            for t in group {
                copy.insert((t, v), id);
            }
        }
    }
    let map = |t: usize, nodes: [usize; 3]| nodes.map(|v| copy.get(&(t, v)).copied().unwrap_or(v));
    for (wall, _) in &mut scaffold.boundary {
        if wall.iter().any(|v| on_shell.contains(v)) {
            let owner = faces
                .get(&sorted(*wall))
                .and_then(|o| (o.len() == 1).then_some(o[0]))
                .ok_or("a wall triangle at a shell has no single tetrahedron")?;
            *wall = map(owner, *wall);
        }
    }
    for (i, (t, k)) in scaffold.shells.iter().enumerate() {
        let [front, back] = owners[i];
        let f = map(front, [t[0], t[2], t[1]]);
        let b = map(back, *t);
        if sorted(f) == sorted(b) {
            return Err(format!(
                "shell triangle {i} has all its corners on free edges"
            ));
        }
        scaffold.boundary.push((f, sides[*k].0));
        scaffold.boundary.push((b, sides[*k].1));
    }
    for (ti, tet) in scaffold.tetrahedra.iter_mut().enumerate() {
        for v in tet.iter_mut() {
            if let Some(&c) = copy.get(&(ti, *v)) {
                *v = c;
            }
        }
    }
    stats.shell_triangles = scaffold.shells.len();
    scaffold.points = points;
    scaffold.shells.clear();
    scaffold.shell_sides = sides.to_vec();
    Ok((scaffold, stats))
}

/// The surface vertices whose layers retract for surface vertex `v`: `v`
/// itself, or with `fixed_rims` its `yield_to` (a rim keeps its stack).
fn yielding(fixed_rims: bool, yield_to: &[Vec<usize>], v: usize) -> Vec<usize> {
    if fixed_rims {
        yield_to[v].clone()
    } else {
        vec![v]
    }
}

/// Check the scaffold, build its boundary surface and the wall layers.
/// Rounds of squeezing the layers where the wall offset spoils the scaffold.
const OFFSET_ROUNDS: usize = 40;
/// A scaffold tetrahedron must keep this share of its volume.
const OFFSET_KEEP: f64 = 1e-3;
const OFFSET_FACTOR: f64 = 0.7;
const OFFSET_MIN: f64 = 0.02;

pub(super) fn prepare(scaffold: &Scaffold, steps: &[f64]) -> Result<Prepared, String> {
    prepare_within(scaffold, steps, None)
}

/// [`prepare`] with the layer height at each surface vertex limited to the
/// share `limit` of it from the start. The layers keep their height along a
/// patch without layers (a symmetry plane) unless they do not fit so.
fn prepare_within(
    scaffold: &Scaffold,
    steps: &[f64],
    limit: Option<&[f64]>,
) -> Result<Prepared, String> {
    if scaffold.fixed_rims {
        return prepare_with(scaffold, steps, limit, front::Rims::Fixed);
    }
    let why = match prepare_with(scaffold, steps, limit, front::Rims::Caps) {
        Ok(done) => return Ok(done),
        Err(why) => why,
    };
    let planes = scaffold.boundary.iter().any(|&(_, tag)| is_slip(tag));
    if !planes || steps.is_empty() || !scaffold.twins.is_empty() {
        return Err(why);
    }
    if crate::trace_enabled() {
        eprintln!("kofl trace: layers give way along the patches without layers too: {why}");
    }
    prepare_with(scaffold, steps, limit, front::Rims::CapsAndPlanes).map_err(|_| why)
}

/// [`prepare_within`] with the rims that give way.
fn prepare_with(
    scaffold: &Scaffold,
    steps: &[f64],
    limit: Option<&[f64]>,
    giving: front::Rims,
) -> Result<Prepared, String> {
    if !scaffold.shells.is_empty() {
        return Err("crack the scaffold along its shells before the dual is built".into());
    }
    if scaffold
        .boundary
        .iter()
        .any(|&(t, tag)| tag == 0 || t.iter().any(|&n| n >= scaffold.points.len()))
    {
        return Err("invalid scaffold boundary node or patch".into());
    }

    for t in &scaffold.tetrahedra {
        if t.iter().any(|&n| n >= scaffold.points.len()) {
            return Err("invalid scaffold tetrahedron node".into());
        }
        let [a, b, c, d] = t.map(|n| scaffold.points[n]);
        let det = (b - a).cross(c - a).dot(d - a);
        if !det.is_finite() || det <= 0. {
            return Err("nonpositive source scaffold tetrahedron".into());
        }
    }
    let mut surface_ids = BTreeMap::new();
    let mut surface_points = Vec::new();
    let mut triangles = Vec::new();
    let mut patches = Vec::new();
    // The shell names each patch by its id; ids no facet uses are left out.
    let mut ids: Vec<usize> = scaffold
        .boundary
        .iter()
        .map(|b| b.1)
        .filter(|&t| !is_hex(t))
        .collect();
    ids.sort_unstable();
    ids.dedup();
    for &(t, tag) in &scaffold.boundary {
        if is_hex(tag) {
            continue;
        }
        let vertices = t.map(|n| {
            *surface_ids.entry(n).or_insert_with(|| {
                let id = surface_points.len();
                surface_points.push(scaffold.points[n]);
                id
            })
        });
        triangles.push(SurfaceTriangle {
            vertices,
            patch: PatchId(ids.binary_search(&tag).unwrap_or(0)),
        });
        patches.push(tag);
    }
    let names = ids.iter().map(|id| id.to_string()).collect();
    // a shell that touches no wall is a closed piece of its own, and so
    // is each region of a scaffold cracked along closed contact surfaces
    // and each region that touches no other
    let one = scaffold.region_points.is_empty();
    let surface = if one && scaffold.twins.is_empty() && scaffold.shell_sides.is_empty() {
        ClosedSurface::with_hollows(surface_points, triangles, names)
    } else {
        ClosedSurface::with_pieces(surface_points, triangles, names)
    }
    .map_err(|e| e.to_string())?;
    let ts: Vec<_> = surface
        .facets()
        .iter()
        .map(|f| f.triangle.vertices)
        .collect();
    // the original surface vertex of every vertex copy at a shell
    let mut twins: Vec<usize> = Vec::new();
    if !scaffold.twins.is_empty() {
        twins = (0..surface.vertices().len()).collect();
        for &(c, o) in &scaffold.twins {
            match (surface_ids.get(&c), surface_ids.get(&o)) {
                (Some(&c), Some(&o)) => twins[c] = o,
                _ => return Err("a shell node copy is not on the boundary".into()),
            }
        }
    }
    intersection::embedded(
        surface.vertices(),
        &front::contact_triangles(&ts, &twins, &patches, &scaffold.passive_sides),
        surface.bounds().extent().max_abs_component(),
    )?;
    let mut rims = BTreeMap::<usize, Vec<Edge>>::new();
    let mut port_edges = BTreeMap::new();
    for (&t, &tag) in ts.iter().zip(&patches) {
        if !is_wall(tag) {
            for (u, v) in edges(t) {
                match port_edges.remove(&(v, u)) {
                    None => {
                        port_edges.insert((u, v), tag);
                    }
                    Some(other) if other != tag && !(is_slip(other) && is_slip(tag)) => {
                        return Err(
                            "two patches without layers (inlet, outlet or no_layers) share an edge"
                                .into(),
                        );
                    }
                    Some(_) => {}
                }
            }
        }
    }
    for ((a, b), tag) in port_edges {
        rims.entry(tag).or_default().push((b, a));
    }
    // Squeeze the layers further where the wall offset would turn a
    // scaffold tetrahedron over or flatten it (thin ribs, tight corners).
    let labels = vec![0; ts.len()];
    // the scaffold's own limit (narrow rings) under the caller's
    let own: Option<Vec<f64>> = (!scaffold.layer_limit.is_empty()).then(|| {
        let mut own = vec![1.0; surface.vertices().len()];
        for (&n, &v) in &surface_ids {
            // a point added later (the copy at a cracked shell) has none
            own[v] = scaffold.layer_limit.get(n).copied().unwrap_or(1.0).min(1.0);
        }
        if let Some(l) = limit {
            for (o, &l) in own.iter_mut().zip(l) {
                *o = o.min(l);
            }
        }
        own
    });
    let limit = own.as_deref().or(limit);
    let mut front = front::advance(
        &surface,
        &patches,
        &labels,
        &rims,
        steps,
        limit,
        &twins,
        &scaffold.passive_sides,
        giving,
        !scaffold.plain_growth,
        scaffold.keep_first_layers,
    )?;
    if !steps.is_empty() {
        let mut neighbours = vec![Vec::new(); scaffold.points.len()];
        for t in &scaffold.tetrahedra {
            for i in 0..4 {
                for j in 0..4 {
                    if i != j {
                        neighbours[t[i]].push(t[j]);
                    }
                }
            }
        }
        // tetrahedra still turned over after their own wall vertices yielded
        let mut stuck: HashSet<usize> = HashSet::new();
        for round in 0..OFFSET_ROUNDS {
            let displacement = offset_interior(scaffold, &surface_ids, &front)?;
            let mut scale = front.scale.clone();
            let mut bad = 0usize;
            let mut now_bad: HashSet<usize> = HashSet::new();
            for (index, t) in scaffold.tetrahedra.iter().enumerate() {
                let [a, b, c, d] = t.map(|n| scaffold.points[n]);
                let [e, f, g, h] = t.map(|n| scaffold.points[n] + displacement[n]);
                let before = (b - a).cross(c - a).dot(d - a);
                let after = (f - e).cross(g - e).dot(h - e);
                if after.is_finite() && after > OFFSET_KEEP * before {
                    continue;
                }
                bad += 1;
                now_bad.insert(index);
                // the wall vertices of the tetrahedron, or the nearest ones
                let mut ring: Vec<usize> = t.to_vec();
                // Still turned over a round later: an interior corner moves
                // with walls the tetrahedron does not touch (the third wall
                // at a box corner), so those yield too.
                if stuck.contains(&index) {
                    for &n in t {
                        if !surface_ids.contains_key(&n) {
                            ring.extend(neighbours[n].iter().copied());
                        }
                    }
                }
                for _ in 0..4 {
                    if ring.iter().any(|n| surface_ids.contains_key(n)) {
                        break;
                    }
                    ring = ring
                        .iter()
                        .flat_map(|&n| neighbours[n].iter().copied())
                        .collect();
                    ring.sort_unstable();
                    ring.dedup();
                }
                for n in ring {
                    if let Some(&v) = surface_ids.get(&n) {
                        for u in yielding(scaffold.fixed_rims, &front.yield_to, v) {
                            scale[u] = (front.scale[u] * OFFSET_FACTOR).max(OFFSET_MIN);
                        }
                    }
                }
            }
            if crate::trace_enabled() {
                eprintln!(
                    "kofl trace: wall offset round {round}: {bad} scaffold tetrahedra turned over or flattened"
                );
            }
            if bad == 0 || scale == front.scale {
                break;
            }
            stuck = now_bad;
            front = front::advance(
                &surface,
                &patches,
                &labels,
                &rims,
                steps,
                Some(&scale),
                &twins,
                &scaffold.passive_sides,
                giving,
                !scaffold.plain_growth,
                scaffold.keep_first_layers,
            )?;
        }
    }
    Ok(Prepared {
        surface,
        patches,
        front,
        surface_ids,
    })
}

/// Move the interior scaffold nodes with the wall offset and return the
/// front point id of every scaffold node.
pub(super) fn map_scaffold(
    scaffold: &Scaffold,
    surface_ids: &BTreeMap<usize, usize>,
    front: &mut front::Front,
) -> Result<Vec<usize>, String> {
    let displacement = offset_interior(scaffold, surface_ids, front)?;
    let mut mapped = Vec::with_capacity(scaffold.points.len());
    for (id, &pos) in scaffold.points.iter().enumerate() {
        mapped.push(if let Some(&v) = surface_ids.get(&id) {
            front.inner[v]
        } else {
            let i = front.points.len();
            front.points.push(pos + displacement[id]);
            i
        });
    }
    Ok(mapped)
}

pub fn build_volume_dual(
    scaffold: Scaffold,
    steps: &[f64],
) -> Result<(DuctMesh, ClosedSurface), String> {
    build_dual(scaffold, steps, None)
}

/// [`build_volume_dual`] on a scaffold whose boundary includes the shell of
/// `core` (tag [`HEX`]): the dual fills the gap between the wall layers and
/// the shell, and every cube of the core becomes one cell, joined to the
/// dual cells through their triangles on the shell.
pub fn build_volume_dual_hex(
    scaffold: Scaffold,
    steps: &[f64],
    core: &crate::hexcore::HexCore,
) -> Result<(DuctMesh, ClosedSurface), String> {
    build_dual(scaffold, steps, Some(core))
}

/// Rebuilds of the dual with thinner layers where layer cells still fail
/// the solver rules after every split (see [`build_dual`]).
const LAYER_RETRIES: usize = 3;

/// One build of the dual: the mesh, or the surface vertices under layer
/// cells that still fail the solver rules after every split, with the
/// layer shares of that build.
enum Attempt {
    Built(Box<(DuctMesh, ClosedSurface)>),
    Folded { walls: Vec<usize>, scale: Vec<f64> },
}

/// The dual of the scaffold with the wall layers. A layer cell that still
/// fails the solver rules when no split is left (a sub-wedge whose own
/// faces fold: the top of the stack in a concave corner, as where a tube
/// passes through a plate) is not split or merged away; the layers under
/// it are squeezed (the share of the height at its surface vertices
/// times `OFFSET_FACTOR`) and the dual is built again, up to
/// [`LAYER_RETRIES`] times: the layers retract locally, as the prism
/// layers of production meshers do in tight corners, and keep their full
/// height everywhere else.
fn build_dual(
    mut scaffold: Scaffold,
    steps: &[f64],
    core: Option<&crate::hexcore::HexCore>,
) -> Result<(DuctMesh, ClosedSurface), String> {
    if scaffold.lift.is_empty() {
        return build_dual_squeezed(&scaffold, steps, core);
    }
    // wall corners on the exact wall are a gain in accuracy, never a
    // reason to refuse a part: where the mesh does not pass its checks
    // with them, it is built with flat wall faces and says so
    match build_dual_squeezed(&scaffold, steps, core) {
        Ok(built) => Ok(built),
        Err(why) => {
            if crate::trace_enabled() {
                eprintln!(
                    "kofl trace: wall corners back on the flat triangles, the mesh with them failed: {why}"
                );
            }
            scaffold.lift = WallLift::default();
            let (mut mesh, surface) = build_dual_squeezed(&scaffold, steps, core)?;
            mesh.measurements.wall_corners = Some(verify::WallCorners {
                given_up: Some(why),
                ..Default::default()
            });
            Ok((mesh, surface))
        }
    }
}

/// [`build_dual`] for the wall corners as `scaffold` has them.
fn build_dual_squeezed(
    scaffold: &Scaffold,
    steps: &[f64],
    core: Option<&crate::hexcore::HexCore>,
) -> Result<(DuctMesh, ClosedSurface), String> {
    let mut limit: Option<Vec<f64>> = None;
    for retry in 0..=LAYER_RETRIES {
        match build_dual_once(
            scaffold,
            steps,
            core,
            limit.as_deref(),
            retry < LAYER_RETRIES,
        )? {
            Attempt::Built(built) => return Ok(*built),
            Attempt::Folded { walls, mut scale } => {
                if crate::trace_enabled() {
                    eprintln!(
                        "kofl trace: dual retry {}: layers squeezed at {} wall vertices under folded layer cells",
                        retry + 1,
                        walls.len()
                    );
                }
                for v in walls {
                    scale[v] = (scale[v] * OFFSET_FACTOR).max(OFFSET_MIN);
                }
                limit = Some(scale);
            }
        }
    }
    Err("the layer cells still fold after the retries".into())
}

fn build_dual_once(
    scaffold: &Scaffold,
    steps: &[f64],
    core: Option<&crate::hexcore::HexCore>,
    limit: Option<&[f64]>,
    may_retry: bool,
) -> Result<Attempt, String> {
    // the sides on which every part of a split cell keeps its faces as
    // one disk: those welded to a twin side, and those shared with the
    // cells of a block added later (the prisms of a swept solid), where
    // the hand-off joins the faces of two cells into one polygon
    let disks: Vec<usize> = {
        let mut tags = scaffold.weld_sides.clone();
        let mut joined: Vec<usize> = scaffold.joined.iter().copied().collect();
        joined.sort_unstable();
        tags.extend(joined);
        tags
    };
    let mut stage = std::time::Instant::now();
    let mut lap = |name: &str| {
        if crate::trace_enabled() {
            eprintln!(
                "kofl trace: dual {name}: {:.2} s{}",
                stage.elapsed().as_secs_f64(),
                crate::trace_memory()
            );
        }
        stage = std::time::Instant::now();
    };
    let Prepared {
        surface,
        patches,
        mut front,
        surface_ids,
    } = prepare_within(scaffold, steps, limit)?;
    lap("layers");
    let mut cuts = Subdivision::default();
    if !scaffold.lift.is_empty() {
        let mut under = vec![usize::MAX; surface_ids.len()];
        for (&n, &v) in &surface_ids {
            under[v] = scaffold.lift.copies.get(&n).copied().unwrap_or(n);
        }
        cuts.lift = Some(Lifted {
            table: &scaffold.lift,
            origin: front.wall_of.iter().map(|&v| under[v]).collect(),
            moved: HashMap::new(),
            dropped: HashSet::new(),
        });
    }
    split_layers(&mut front, &mut cuts)?;
    lap("layer split");
    let mapped = map_scaffold(scaffold, &surface_ids, &mut front)?;
    lap("interior offset");
    let p = &mut front.points;
    let mut dual = Duals::new(mapped.len(), &scaffold.tetrahedra);
    // the pieces a vertex has so far
    let mut filled = vec![0usize; mapped.len()];
    // the corner pieces of every tetrahedron, for `settle_lift`
    let mut pieces: Vec<[usize; 4]> = Vec::new();
    for (index, t) in scaffold.tetrahedra.iter().enumerate() {
        let q = t.map(|n| mapped[n]);
        let [a, b, c, d] = q.map(|n| p[n]);
        let six = (b - a).cross(c - a).dot(d - a);
        if !six.is_finite() || six <= 0. {
            return Err(format!(
                "inverted scaffold tetrahedron {index} after wall offset, determinant {six}"
            ));
        }
        let centroid = center(p, &q);
        let corners: [usize; 4] = std::array::from_fn(|i| {
            let corner = filled[t[i]];
            filled[t[i]] += 1;
            corner
        });
        let mut made = [Corner {
            volume: six / 24.,
            ..Corner::default()
        }; 4];
        // the faces a piece has so far
        let mut faces = [0usize; 4];
        if cuts.lift.is_some() {
            pieces.push(corners);
        }
        // Each four-point face lies in the affine plane where the two
        // endpoint barycentric coordinates are equal.
        for [i, j, k, l] in [
            [0, 1, 2, 3],
            [0, 2, 3, 1],
            [0, 3, 1, 2],
            [1, 2, 0, 3],
            [1, 3, 2, 0],
            [2, 3, 0, 1],
        ] {
            let edge = cuts.mid(p, q[i], q[j]);
            let f = cuts.face(p, [q[i], q[j], q[k]]);
            let g = cuts.face(p, [q[i], q[j], q[l]]);
            made[i].set_face(faces[i], [edge, f, centroid, g], t[j]);
            faces[i] += 1;
            made[j].set_face(faces[j], [g, centroid, f, edge], t[i]);
            faces[j] += 1;
        }
        // The three tetrahedron faces through each vertex bound its corner
        // piece. They become cell faces only where a dual cell is split.
        for i in 0..4 {
            let v = q[i];
            let others: Vec<usize> = (0..4).filter(|&k| k != i).collect();
            let mut hint = p[v] + p[centroid];
            for (side, (x, y, z)) in [
                (others[0], others[1], others[2]),
                (others[1], others[2], others[0]),
                (others[2], others[0], others[1]),
            ]
            .into_iter()
            .enumerate()
            {
                let (ma, mb) = (cuts.mid(p, v, q[x]), cuts.mid(p, v, q[y]));
                let f = cuts.face(p, [v, q[x], q[y]]);
                hint = hint + p[ma] + p[f];
                made[i].set_side(
                    side,
                    sorted([t[i], t[x], t[y]]),
                    corner_side(p, [v, q[x], q[y], q[z]], [ma, f, mb]),
                );
            }
            made[i].centre = hint / 8.;
            dual.corners[dual.first[t[i]] + corners[i]] = made[i];
        }
    }
    drop(filled);
    let mut fine: Vec<(usize, Fine)> = Vec::with_capacity(6 * scaffold.boundary.len());
    for &(t, patch) in &scaffold.boundary {
        let split = cuts.split(p, t.map(|n| mapped[n]));
        for (j, nodes) in split.into_iter().enumerate() {
            fine.push((t[j / 2], (nodes, patch, sorted(t))));
        }
    }
    dual.set_boundary(&fine);
    drop(fine);
    lap("dual pieces");
    // A move onto the exact wall is taken back where a piece of a cell
    // would fold with it.
    let mut wall_corners = None;
    if let Some(lift) = &mut cuts.lift {
        let back = settle_lift(p, &scaffold.tetrahedra, &pieces, &dual, &front.cells, lift);
        if crate::trace_enabled() {
            eprintln!(
                "kofl trace: wall corners: {} points moved, the corners of {back} surface edges and triangles put back",
                lift.moved.len(),
            );
        }
        wall_corners = Some(verify::WallCorners {
            points_moved: lift.moved.len(),
            put_back: back,
            given_up: None,
        });
        lap("wall corners settled");
    }
    let layer_parts = merge_layer_prisms(&mut front, |patch| {
        scaffold.joined.contains(&patch) || scaffold.weld_sides.contains(&patch)
    });
    lap("polygon prisms");
    let p = &mut front.points;
    // A piece with a corner moved onto the exact wall is no quarter of
    // its tetrahedron any more: its volume is that inside its own faces.
    if let Some(lift) = &cuts.lift
        && !lift.moved.is_empty()
    {
        for id in 0..dual.len() {
            let (corners, boundary) = dual.cell_mut(id);
            for corner in corners.iter_mut() {
                let touched = corner.points().any(|n| lift.moved.contains_key(&n));
                if touched {
                    corner.volume = piece_volume(p, corner, boundary).map_err(|e| {
                        format!("{e} at volume node {id} with its wall corners on the exact wall")
                    })?;
                }
            }
        }
    }
    // what the moved corners add to the surface's volume and patch areas
    let change = cuts
        .lift
        .as_ref()
        .filter(|l| !l.moved.is_empty())
        .map(|l| surface_change(&surface, &patches, p, l));
    // The middles of the edges and faces, the moves onto the exact wall
    // and the pieces by tetrahedron are not read again: they go before the
    // cells are made and checked, where the memory peaks.
    drop((cuts, pieces));
    lap("piece volumes");
    // Wall prisms of the innermost layer by their inner end triangle.
    let mut prisms = HashMap::new();
    for (index, cell) in front.cells.iter().enumerate() {
        for face in cell.element.faces() {
            if let [a, b, c] = face[..] {
                prisms.insert(sorted([a, b, c]), index);
            }
        }
    }
    let prism_centres: Vec<Vec3> = front
        .cells
        .iter()
        .map(|c| shell_centroid(p, c.element.faces().iter().map(|f| &f[..])))
        .collect();
    // Dual quadrilaterals of cells already split, by the part that owns them.
    let mut split_quads: HashMap<[usize; 4], usize> = HashMap::new();
    // Per cell: its sub-wedges or its dual cell and corner pieces; per dual
    // cell: its cells.
    let mut columns: HashMap<usize, Vec<usize>> = HashMap::new();
    for (id, (_, column)) in layer_parts.iter().enumerate() {
        columns.entry(*column).or_default().push(id);
    }
    let mut origin: Vec<Origin> = layer_parts
        .into_iter()
        .map(|(pieces, column)| Origin::Layer(pieces, column))
        .collect();
    let mut cells_of: Vec<Vec<usize>> = vec![Vec::new(); dual.len()];
    let layered = !steps.is_empty();
    for id in 0..dual.len() {
        let cell = &dual.cell(id);
        let volume: f64 = cell.corners.iter().map(|c| c.volume).sum();
        if volume <= 0. {
            return Err(format!("unused volume node {id}"));
        }
        let site = mapped[id];
        let owner_offset = front.cells.len();
        let wall = |nodes: &[usize; 3]| prisms.get(&sorted(*nodes)).map(|&c| prism_centres[c]);
        let mut parts: Vec<Vec<usize>> = Vec::new();
        // a node on a shell's free edge: both sides of one shell
        let shell_normal = scaffold.shell_sides.iter().find_map(|&(front, back)| {
            let f = cell.boundary.iter().find(|b| b.1 == front)?;
            cell.boundary.iter().find(|b| b.1 == back)?;
            let [a, b, c] = f.0.map(|n| p[n]);
            // a front face points out of the fluid, against the normal
            Some((b - a).cross(c - a) * -1.)
        });
        let first = match shell_normal {
            Some(n) => split_shell_edge(p, site, cell, n, &disks),
            None => {
                let parts = split_reentrant(p, site, cell, &wall, &disks);
                if parts.len() == 1 && !scaffold.crease_sides.is_empty() {
                    split_crease(p, site, cell, &scaffold.crease_sides, &disks)
                } else {
                    parts
                }
            }
        };
        for part in first {
            let split = split_invalid(p, cell, part, &parts, &split_quads, None, &disks);
            parts.extend(split);
        }
        if parts.len() > 1 {
            for (k, group) in parts.iter().enumerate() {
                for &c in group {
                    for f in &cell.corners[c].faces() {
                        split_quads.insert(quad_key(f), owner_offset + k);
                    }
                }
            }
        }
        for (part, group) in parts.into_iter().enumerate() {
            let (built, boundary) = build_part(p, cell, &group, site, layered, owner_offset + part);
            front.cells.push(built);
            front.boundary.extend(boundary);
            cells_of[id].push(owner_offset + part);
            origin.push(Origin::Core(id, group));
        }
    }
    // Repeat the split until the mesh as exported passes the solver rules:
    // a core cell that fails (or whose layer neighbour fails) is split again
    // into halves by volume, until it passes or is a single corner piece.
    // After the first check of the whole mesh only the cells near a split
    // are checked again (verify::ExportedCheck), with the same verdicts.
    drop((prisms, prism_centres));
    lap("dual cells");
    if let Some(core) = core {
        super::hex_join::join(core, p, &mut front.cells, &mut front.boundary)?;
    }
    // the cubes of a hex core sit between the first dual cells and those
    // added by the splits below
    origin.resize(front.cells.len(), Origin::Cube);
    // the two sides of a welded interface as the hand-off joins them: each
    // node of a second side keyed by its twin of the first side
    let canon = weld_twins(p, &front.boundary, &scaffold.weld_sides)?;
    let mut exported = verify::ExportedCheck::new_joined(
        p,
        &front.cells,
        canon,
        &front.boundary,
        &scaffold.joined,
    )?;
    lap("first check");
    loop {
        let failing = exported.failing();
        let mut split_core = std::collections::BTreeSet::new();
        let mut split_layer = std::collections::BTreeSet::new();
        for (id, neighbours) in failing {
            match &origin[*id] {
                Origin::Core(..) => {
                    split_core.insert(*id);
                }
                // A polygon prism that fails splits its whole column into
                // the prisms of each wall-triangle corner (two sub-wedges,
                // whose faces keep the wall vertex); one of those that fails
                // goes back to its two sub-wedges.
                &Origin::Layer(pieces, column) if pieces > 2 => {
                    split_layer.extend(
                        columns[&column]
                            .iter()
                            .filter(|&&c| matches!(origin[c], Origin::Layer(p, _) if p > 2)),
                    );
                }
                Origin::Layer(2, _) => {
                    split_layer.insert(*id);
                }
                // a single sub-wedge or a cube of a hex core: its core
                // neighbours split
                Origin::Layer(..) | Origin::Cube => split_core.extend(
                    neighbours
                        .iter()
                        .filter(|&&n| matches!(origin[n], Origin::Core(..))),
                ),
            }
        }
        split_core.retain(|&c| matches!(&origin[c], Origin::Core(_, group) if group.len() > 1));
        if crate::trace_enabled() {
            eprintln!(
                "kofl trace: split again: {} cells fail as exported, {} core cells to split, {} layer prisms to split",
                failing.len(),
                split_core.len(),
                split_layer.len()
            );
        }
        if split_core.is_empty() && split_layer.is_empty() {
            // layer cells that fail with nothing left to split: squeeze the
            // layers under them and build again
            let mut walls: Vec<usize> = failing
                .keys()
                .filter(|&&id| matches!(origin[id], Origin::Layer(..)))
                .flat_map(|&id| front.cells[id].element.nodes().to_vec())
                .filter_map(|n| front.wall_of.get(n).copied())
                .flat_map(|v| yielding(scaffold.fixed_rims, &front.yield_to, v))
                .collect();
            walls.sort_unstable();
            walls.dedup();
            if may_retry && !walls.is_empty() && !steps.is_empty() {
                return Ok(Attempt::Folded {
                    walls,
                    scale: front.scale.clone(),
                });
            }
            break;
        }
        let mut owned: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, b) in front.boundary.iter().enumerate() {
            if split_layer.contains(&b.owner) {
                owned.entry(b.owner).or_default().push(i);
            }
        }
        for c in split_layer {
            let Origin::Layer(_, column) = origin[c] else {
                continue;
            };
            let pieces = layer_pieces(&front.cells[c].element);
            let groups: Vec<Vec<[usize; 6]>> = if pieces.len() > 2 {
                pieces.chunks(2).map(<[_]>::to_vec).collect()
            } else {
                pieces.iter().map(|&w| vec![w]).collect()
            };
            exported.remove(c, &front.cells[c].element);
            let level = front.cells[c].layer;
            let mut ids = Vec::with_capacity(groups.len());
            for (k, group) in groups.iter().enumerate() {
                let cell = prism_cell(p, group.clone(), level);
                let id = if k == 0 {
                    front.cells[c] = cell;
                    origin[c] = Origin::Layer(group.len(), column);
                    c
                } else {
                    front.cells.push(cell);
                    origin.push(Origin::Layer(group.len(), column));
                    let id = front.cells.len() - 1;
                    columns.entry(column).or_default().push(id);
                    id
                };
                exported.insert(id, &front.cells[id].element);
                ids.push(id);
            }
            // each boundary face of the prism goes to the part that has it
            for &i in owned.get(&c).into_iter().flatten() {
                let key = sorted_ring(&front.boundary[i].nodes);
                if let Some(k) = groups.iter().position(|group| {
                    group.iter().any(|&w| {
                        Element::Wedge(w)
                            .faces()
                            .iter()
                            .any(|f| sorted_ring(f) == key)
                    })
                }) {
                    front.boundary[i].owner = ids[k];
                }
            }
        }
        front.boundary.retain(|b| !split_core.contains(&b.owner));
        for c in split_core {
            let Origin::Core(d, group) = origin[c].clone() else {
                continue;
            };
            let cell = &dual.cell(d);
            let earlier: Vec<Vec<usize>> = cells_of[d]
                .iter()
                .filter(|&&o| o != c)
                .filter_map(|&o| match &origin[o] {
                    Origin::Core(_, g) => Some(g.clone()),
                    Origin::Layer(..) | Origin::Cube => None,
                })
                .collect();
            let half = group.iter().map(|&k| cell.corners[k].volume).sum::<f64>() / 2.;
            let pieces = split_invalid(p, cell, group, &earlier, &split_quads, Some(half), &disks);
            for (k, piece) in pieces.into_iter().enumerate() {
                let id = if k == 0 { c } else { front.cells.len() };
                for &corner in &piece {
                    for f in &cell.corners[corner].faces() {
                        split_quads.insert(quad_key(f), id);
                    }
                }
                let (built, boundary) = build_part(p, cell, &piece, mapped[d], layered, id);
                exported.join(&boundary, &scaffold.joined);
                front.boundary.extend(boundary);
                if k == 0 {
                    exported.remove(c, &front.cells[c].element);
                    front.cells[c] = built;
                    origin[c] = Origin::Core(d, piece);
                } else {
                    front.cells.push(built);
                    cells_of[d].push(id);
                    origin.push(Origin::Core(d, piece));
                }
                exported.insert(id, &front.cells[id].element);
            }
        }
        exported.recheck(p, &front.cells)?;
    }
    lap("split again");
    // one face between a layer cell and the core per wall triangle corner
    // and its two half edges, less or more where a merge changed them
    let mut interfaces = patches.iter().filter(|&&p| is_wall(p)).count() * 6;
    let mut merged = None;
    if let Some(above) = scaffold.merge_above {
        let (stats, change) = super::merge::merge_across(
            p,
            &mut front.cells,
            &mut front.boundary,
            &mut exported,
            above,
        )?;
        interfaces = interfaces
            .checked_add_signed(change)
            .ok_or("the merges removed more layer-to-core faces than there were")?;
        if crate::trace_enabled() {
            eprintln!(
                "kofl trace: merge above {above}°: {} merges, faces above {} -> {}, worst {:.2}° -> {:.2}°, {} refused, {} between layer cells",
                stats.merged,
                stats.faces_above[0],
                stats.faces_above[1],
                stats.worst[0],
                stats.worst[1],
                stats.refused,
                stats.between_layer_cells
            );
        }
        merged = Some(stats);
        lap("merge");
    }
    // the splits above re-add the dual triangles on the shell as boundary
    front.boundary.retain(|b| !is_hex(b.patch));
    compact_points(p, &mut front.cells, &mut front.boundary);
    // The tables of the build go before the last check, which makes its
    // own of the whole mesh: with both the check was the peak of memory.
    drop((exported, dual, origin, cells_of, split_quads, columns));
    lap("compact");
    // a layered wall on a welded side (a fluid against a solid, MD-13) is
    // judged as exported, as the splits above judged it: its wall faces
    // are faces between two cells
    let layered_weld = scaffold.weld_sides.iter().any(|&t| is_wall(t));
    let canon = if layered_weld {
        weld_twins(p, &front.boundary, &scaffold.weld_sides)?
    } else {
        None
    };
    let mut measurements = verify::check_welded(
        &surface,
        &patches,
        p,
        &front.cells,
        &front.boundary,
        steps.len(),
        interfaces,
        (canon, &scaffold.joined),
        change.as_ref(),
    )?;
    measurements.merge = merged;
    measurements.wall_corners = wall_corners;
    measurements.growth = (!steps.is_empty()).then_some(front.growth);
    lap("final check");
    Ok(Attempt::Built(Box::new((
        DuctMesh {
            points: front.points,
            cells: front.cells,
            boundary: front.boundary,
            measurements,
            patches: classic_patches(),
        },
        surface,
    ))))
}

/// The twin of every node on the second side of each welded pair of sides
/// (`weld` lists the sides in pairs): the node of the first side at the same
/// place. `None` when there is nothing to weld.
fn weld_twins(
    p: &[Vec3],
    boundary: &[BoundaryFace],
    weld: &[usize],
) -> Result<Option<Vec<usize>>, String> {
    if weld.is_empty() {
        return Ok(None);
    }
    let extent = p
        .iter()
        .fold(0.0f64, |m, x| m.max(x.max_abs_component()))
        .max(1e-300);
    let h = 1e-9 * extent;
    let key = |x: Vec3| {
        (
            (x.x / h).round() as i64,
            (x.y / h).round() as i64,
            (x.z / h).round() as i64,
        )
    };
    let mut canon: Vec<usize> = (0..p.len()).collect();
    for pair in weld.chunks(2) {
        let [first, second] = pair else {
            return Err("welded sides come in pairs".into());
        };
        let mut at: HashMap<(i64, i64, i64), usize> = HashMap::new();
        for f in boundary.iter().filter(|f| f.patch == *first) {
            for &v in &f.nodes {
                at.insert(key(p[v]), v);
            }
        }
        for f in boundary.iter().filter(|f| f.patch == *second) {
            for &v in &f.nodes {
                let k = key(p[v]);
                let mut twin = None;
                'search: for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            if let Some(&w) = at.get(&(k.0 + dx, k.1 + dy, k.2 + dz))
                                && (p[w] - p[v]).length() <= 2.0 * h
                            {
                                twin = Some(w);
                                break 'search;
                            }
                        }
                    }
                }
                canon[v] = twin
                    .ok_or_else(|| format!("a node of a welded side has no twin at {:?}", p[v]))?;
            }
        }
    }
    Ok(Some(canon))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Rim rule (2026-12-02, the heat exchanger's 2 mm STL). Invariant:
    /// the layers at a vertex on the rim of a port or a cut never retract;
    /// when they must, its free wall neighbours give way (`yield_to`). A
    /// cut's layer rows are placed by the sweep before the polyhedral mesh
    /// exists, so a rim node squeezed by the wall offset sat 0.059 mm off
    /// its sweep node and the join left a hexahedron open. Breaking it
    /// lets the offset rounds and the dual retries squeeze a rim again.
    #[test]
    fn a_rim_keeps_its_layers_and_its_wall_neighbours_yield() {
        // unit cube: the top (z = 1) a port, the rest wall; each side
        // fanned about its centre so the walls have vertices off the rim
        let mut points: Vec<Vec3> = (0..8)
            .map(|i| Vec3::new((i & 1) as f64, ((i >> 1) & 1) as f64, (i >> 2) as f64))
            .collect();
        let centre = Vec3::new(0.5, 0.5, 0.5);
        let mut faces: Vec<([usize; 3], usize)> = Vec::new();
        let mut push = |t: [usize; 3], tag: usize, points: &[Vec3]| {
            let [a, b, c] = t.map(|v| points[v]);
            let outward = (b - a).cross(c - a).dot((a + b + c) / 3.0 - centre) > 0.0;
            faces.push((if outward { t } else { [t[0], t[2], t[1]] }, tag));
        };
        push([4, 5, 7], 1, &points);
        push([4, 7, 6], 1, &points);
        push([0, 1, 3], WALL, &points);
        push([0, 3, 2], WALL, &points);
        for side in [[0, 1, 5, 4], [1, 3, 7, 5], [3, 2, 6, 7], [2, 0, 4, 6]] {
            let mid = side.iter().fold(Vec3::ZERO, |s, &v| s + points[v]) / 4.0;
            points.push(mid);
            let m = points.len() - 1;
            for k in 0..4 {
                push([side[k], side[(k + 1) % 4], m], WALL, &points);
            }
        }
        let patches: Vec<usize> = faces.iter().map(|f| f.1).collect();
        let triangles = faces
            .iter()
            .map(|&(t, tag)| SurfaceTriangle {
                vertices: t,
                patch: PatchId(usize::from(tag != 1)),
            })
            .collect();
        let names = ["1", "3"].map(String::from).to_vec();
        let surface = ClosedSurface::new(points, triangles, names).unwrap();
        let mut open = BTreeMap::new();
        for (f, &tag) in surface.facets().iter().zip(&patches) {
            if tag == 1 {
                for (u, v) in edges(f.triangle.vertices) {
                    if open.remove(&(v, u)).is_none() {
                        open.insert((u, v), ());
                    }
                }
            }
        }
        let mut rims = BTreeMap::<usize, Vec<Edge>>::new();
        rims.insert(1, open.keys().map(|&(a, b)| (b, a)).collect());
        let labels = vec![0; patches.len()];
        let front = front::advance(
            &surface,
            &patches,
            &labels,
            &rims,
            &[0.05],
            None,
            &[],
            &[],
            front::Rims::Caps,
            true,
            0,
        )
        .unwrap();
        // the rim: the top corners 4..8; free walls: the bottom and the centres
        for (v, to) in front.yield_to.iter().enumerate().take(8).skip(4) {
            let mut to = to.clone();
            to.sort_unstable();
            let below = v - 4;
            let mut want: Vec<usize> = vec![below];
            // the centres of the two sides at this corner
            for (k, side) in [[0, 1, 5, 4], [1, 3, 7, 5], [3, 2, 6, 7], [2, 0, 4, 6]]
                .iter()
                .enumerate()
            {
                if side.contains(&v) {
                    want.push(8 + k);
                }
            }
            want.sort_unstable();
            assert_eq!(to, want, "rim vertex {v}");
        }
        for v in (0..4).chain(8..12) {
            assert_eq!(front.yield_to[v], vec![v], "wall vertex {v}");
        }
    }

    /// Keep rule (SW-18). Invariant: a point inside the cap of an opening
    /// moves by the share of the cap's similarity it is limited to, as the
    /// points on the cap's rim do. The rounds of the wall offset lower the
    /// share of every surface point of a scaffold tetrahedron that turns
    /// over; a cap point that moves its whole way whatever its share
    /// passes its squeezed neighbours on the rim, and the tetrahedron
    /// between them stays turned over: beside the edge of a duct with two
    /// walls at 40° the similarity is nearly three layer stacks long, and
    /// the build ended with "inverted scaffold tetrahedron after wall
    /// offset" for two in forty ducts whose height differed in the last
    /// digits, and on another machine for the duct of the command-line
    /// test itself. Where the rim itself is squeezed (at a gap, or by
    /// those rounds) the inside takes no more than the mean of the shares
    /// around it, so the cap shrinks with its rim: a point inside that
    /// kept its whole way beside a rim squeezed to the gap at a sharp
    /// corner passed the rim. That test meshes one such duct, which
    /// passes or fails with the last digit of the scaffold; only this one
    /// names the rule.
    #[test]
    fn a_point_inside_a_cap_moves_by_the_share_it_is_limited_to() {
        // unit cube: the top (z = 1) a port fanned about a point off its
        // centre, the bottom and the sides wall
        let mut points: Vec<Vec3> = (0..8)
            .map(|i| Vec3::new((i & 1) as f64, ((i >> 1) & 1) as f64, (i >> 2) as f64))
            .collect();
        let centre = Vec3::new(0.5, 0.5, 0.5);
        let inside = points.len();
        points.push(Vec3::new(0.25, 0.25, 1.0));
        let mut faces: Vec<([usize; 3], usize)> = Vec::new();
        let mut push = |t: [usize; 3], tag: usize| {
            let [a, b, c] = t.map(|v| points[v]);
            let outward = (b - a).cross(c - a).dot((a + b + c) / 3.0 - centre) > 0.0;
            faces.push((if outward { t } else { [t[0], t[2], t[1]] }, tag));
        };
        for (a, b) in [(4, 5), (5, 7), (7, 6), (6, 4)] {
            push([a, b, inside], 1);
        }
        push([0, 1, 3], WALL);
        push([0, 3, 2], WALL);
        for side in [[0, 1, 5, 4], [1, 3, 7, 5], [3, 2, 6, 7], [2, 0, 4, 6]] {
            push([side[0], side[1], side[2]], WALL);
            push([side[0], side[2], side[3]], WALL);
        }
        let patches: Vec<usize> = faces.iter().map(|f| f.1).collect();
        let triangles = faces
            .iter()
            .map(|&(t, tag)| SurfaceTriangle {
                vertices: t,
                patch: PatchId(usize::from(tag != 1)),
            })
            .collect();
        let names = ["1", "3"].map(String::from).to_vec();
        let surface = ClosedSurface::new(points.clone(), triangles, names).unwrap();
        let mut open = BTreeMap::new();
        for (f, &tag) in surface.facets().iter().zip(&patches) {
            if tag == 1 {
                for (u, v) in edges(f.triangle.vertices) {
                    if open.remove(&(v, u)).is_none() {
                        open.insert((u, v), ());
                    }
                }
            }
        }
        let mut rims = BTreeMap::<usize, Vec<Edge>>::new();
        rims.insert(1, open.keys().map(|&(a, b)| (b, a)).collect());
        let labels = vec![0; patches.len()];
        let moved_with = |limit: Option<&[f64]>, giving: front::Rims| {
            let front = front::advance(
                &surface,
                &patches,
                &labels,
                &rims,
                &[0.05],
                limit,
                &[],
                &[],
                giving,
                true,
                0,
            )
            .unwrap();
            front.points[front.inner[inside]] - points[inside]
        };
        let moved = |limit: Option<&[f64]>| moved_with(limit, front::Rims::Caps);
        // the similarity about the cap's centre: 0.05 of the way per radius 0.5
        let whole = moved(None);
        assert!(
            (whole - Vec3::new(0.025, 0.025, 0.0)).length() < 1e-12,
            "{whole:?}"
        );
        let mut limit = vec![1.0; points.len()];
        assert!((moved(Some(&limit)) - whole).length() < 1e-12);
        limit[inside] = 0.3;
        let part = moved(Some(&limit));
        assert!((part - whole * 0.3).length() < 1e-12, "{part:?}");
        // one of the four rim points around it squeezed to a fifth: the
        // inside takes the mean of its rim, 0.8
        limit[inside] = 1.0;
        limit[4] = 0.2;
        let blend = moved(Some(&limit));
        assert!((blend - whole * 0.8).length() < 1e-12, "{blend:?}");
        // a rim that keeps its stack (the cut of a sweep fill) is no
        // reason for the inside to give way
        assert!((moved_with(Some(&limit), front::Rims::Fixed) - whole).length() < 1e-12);
    }

    /// A duct of length 0.25 whose section is a wedge of 30° (base 1 on
    /// y = 0, apex up), both ends ports, 32 pieces a side and 20 rows:
    /// the surface, its tags, its rims, and the ids of the points of the
    /// side from corner `k` to the next at row `r` (`side[k][r][s]`).
    #[allow(clippy::type_complexity)]
    fn wedge_30() -> (
        ClosedSurface,
        Vec<usize>,
        BTreeMap<usize, Vec<Edge>>,
        Vec<Vec<Vec<usize>>>,
    ) {
        let h = 0.5 / 15f64.to_radians().tan();
        let corners = [
            Vec3::new(-0.5, 0.0, 0.0),
            Vec3::new(0.5, 0.0, 0.0),
            Vec3::new(0.0, h, 0.0),
        ];
        let (n, rows, length) = (32usize, 20usize, 0.25);
        let centre = Vec3::new(0.0, h / 3.0, length / 2.0);
        let mut points: Vec<Vec3> = Vec::new();
        let mut ids: BTreeMap<[i64; 3], usize> = BTreeMap::new();
        let mut id = |p: Vec3| {
            let k = [p.x, p.y, p.z].map(|c| (c * 1e9).round() as i64);
            *ids.entry(k).or_insert_with(|| {
                points.push(p);
                points.len() - 1
            })
        };
        let mut faces: Vec<([usize; 3], usize, [Vec3; 3])> = Vec::new();
        let mut push = |p: [Vec3; 3], tag: usize, id: &mut dyn FnMut(Vec3) -> usize| {
            let outward = (p[1] - p[0])
                .cross(p[2] - p[0])
                .dot((p[0] + p[1] + p[2]) / 3.0 - centre);
            let p = if outward > 0.0 { p } else { [p[0], p[2], p[1]] };
            faces.push((p.map(&mut *id), tag, p));
        };
        for (tag, z) in [(1, 0.0), (2, length)] {
            let at = |i: usize, j: usize| {
                let (u, v) = (i as f64 / n as f64, j as f64 / n as f64);
                corners[0]
                    + (corners[1] - corners[0]) * u
                    + (corners[2] - corners[0]) * v
                    + Vec3::new(0.0, 0.0, z)
            };
            for i in 0..n {
                for j in 0..n - i {
                    push([at(i, j), at(i + 1, j), at(i, j + 1)], tag, &mut id);
                    if i + j + 1 < n {
                        push([at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)], tag, &mut id);
                    }
                }
            }
        }
        let mut side = vec![vec![Vec::new(); rows + 1]; 3];
        for k in 0..3 {
            let (a, b) = (corners[k], corners[(k + 1) % 3]);
            let at = |s: usize, r: usize| {
                a + (b - a) * (s as f64 / n as f64)
                    + Vec3::new(0.0, 0.0, length * r as f64 / rows as f64)
            };
            for r in 0..rows {
                for s in 0..n {
                    push([at(s, r), at(s + 1, r), at(s + 1, r + 1)], WALL, &mut id);
                    push([at(s, r), at(s + 1, r + 1), at(s, r + 1)], WALL, &mut id);
                }
            }
            for (r, row) in side[k].iter_mut().enumerate() {
                *row = (0..=n).map(|s| id(at(s, r))).collect();
            }
        }
        let patches: Vec<usize> = faces.iter().map(|f| f.1).collect();
        let triangles = faces
            .iter()
            .map(|&(t, tag, _)| SurfaceTriangle {
                vertices: t,
                patch: PatchId(match tag {
                    1 => 0,
                    WALL => 1,
                    _ => 2,
                }),
            })
            .collect();
        let names = ["1", "3", "2"].map(String::from).to_vec();
        let surface = ClosedSurface::new(points, triangles, names).unwrap();
        let mut rims = BTreeMap::<usize, Vec<Edge>>::new();
        for port in [1, 2] {
            let mut open = BTreeMap::new();
            for (f, &tag) in surface.facets().iter().zip(&patches) {
                if tag == port {
                    for (u, v) in edges(f.triangle.vertices) {
                        if open.remove(&(v, u)).is_none() {
                            open.insert((u, v), ());
                        }
                    }
                }
            }
            rims.insert(port, open.keys().map(|&(a, b)| (b, a)).collect());
        }
        (surface, patches, rims, side)
    }

    /// Keep rule (SW-18). Invariant (PRI-02): at a sharp corner of an
    /// opening the wall layers on the opening give way with the wall. The
    /// way of a rim point along the opening is no longer than the share
    /// of the gap the wall layers take (0.3), the wall points one row
    /// behind the rim slide along the wall with it, no triangle of the
    /// opening is turned over, and the rim away from the corner keeps its
    /// whole height. The cap of an opening shrinks about its centre, so
    /// beside a corner of 30° a rim point slides 3.7 layer heights along
    /// the wall for each height: with a rim that kept its whole height
    /// the layers on the opening ran into each other ("layer 2 front:
    /// surface collision ... near the tip on the inlet"), and a wall
    /// point beside the rim whose direction grew longer than three
    /// heights lost the slide its neighbours kept, so inner cells between
    /// them turned over. The ducts of the command-line tests pass or fail
    /// with the last digits of their inner mesh; only this test names
    /// the three rules.
    #[test]
    fn the_layers_on_an_opening_give_way_with_the_wall_at_a_sharp_corner() {
        let (surface, patches, rims, side) = wedge_30();
        let points = surface.vertices().to_vec();
        let labels = vec![0; patches.len()];
        let height = 0.02;
        let front = front::advance(
            &surface,
            &patches,
            &labels,
            &rims,
            &[height],
            None,
            &[],
            &[],
            front::Rims::Caps,
            true,
            0,
        )
        .unwrap();
        let moved = |v: usize| front.points[front.inner[v]] - points[v];
        let apex = points[side[1][0][32]];
        let pieces = 32;
        // the two long sides, eight rim points from the apex down each
        for (k, steps) in [(1usize, 24..32usize), (2, 1..9)] {
            for s in steps {
                let (rim, behind) = (side[k][0][s], side[k][1][s]);
                let gap = 2.0 * (points[rim] - apex).length() * 15f64.to_radians().tan();
                let way = moved(rim).length();
                assert!(way <= 0.3 * gap * (1.0 + 1e-6), "{k} {s}: {way} of {gap}");
                assert!(way > 0.1 * gap, "{k} {s}: {way} of {gap}");
                // both slide down, away from the apex
                assert!(
                    moved(behind).y < 0.8 * moved(rim).y,
                    "{k} {s}: {:?}",
                    moved(behind)
                );
            }
        }
        // the middle of the base keeps its height
        assert_eq!(front.scale[side[0][0][pieces / 2]], 1.0);
        for (f, &tag) in surface.facets().iter().zip(&patches) {
            if !is_wall(tag) {
                let t = f.triangle.vertices;
                let [a, b, c] = t.map(|v| points[v]);
                let [p, q, r] = t.map(|v| points[v] + moved(v));
                let kept = (q - p).cross(r - p).dot((b - a).cross(c - a));
                assert!(
                    kept > 0.0,
                    "a triangle of an opening is turned over at {a:?}"
                );
            }
        }
        // a rim that must keep its stack (the cut of a sweep fill) does
        let fixed = front::advance(
            &surface,
            &patches,
            &labels,
            &rims,
            &[height],
            None,
            &[],
            &[],
            front::Rims::Fixed,
            true,
            0,
        )
        .unwrap();
        assert_eq!(fixed.scale[side[1][0][pieces - 1]], 1.0);
    }

    /// Keep rule (SW-18). Invariant: a polygon prism takes the corners of a
    /// wall vertex whose triangles lie on one patch and turn by less than
    /// 30°; a crease or a patch border separates them. Joining across a
    /// crease or a patch border breaks this (a layer cell would then reach
    /// round an edge, or carry two patches); only this test checks the
    /// sectors apart from a built mesh.
    #[test]
    fn sectors_part_at_creases_and_patch_borders() {
        // four triangles around vertex 0; vertex 4 is folded up by 45°
        let points = [
            Vec3::new(0., 0., 0.),
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 1., 0.),
            Vec3::new(-1., 0., 0.),
            Vec3::new(0., -0.7, 0.7),
        ];
        let triangles = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 1]];
        // corner 0 of each triangle stands on vertex 0
        let at_zero = |patches: &[Option<usize>]| {
            let sectors = prism_sectors(&points, &triangles, patches);
            [0, 1, 2, 3].map(|k| sectors[3 * k])
        };
        let one = [Some(3); 4];
        assert_eq!(at_zero(&one), [0, 0, 6, 6]);
        let two = [Some(3), Some(4), Some(3), Some(3)];
        assert_eq!(at_zero(&two), [0, 3, 6, 6]);
        let none = [Some(3), None, Some(3), Some(3)];
        assert_eq!(at_zero(&none), [0, 3, 6, 6]);
        // flat: one sector all round
        let mut flat = points;
        flat[4] = Vec3::new(0., -1., 0.);
        let sectors = prism_sectors(&flat, &triangles, &one);
        assert_eq!([0, 1, 2, 3].map(|k| sectors[3 * k]), [0; 4]);
    }

    /// Keep rule (SW-18). Invariant: a polygon prism's faces are the faces of
    /// its sub-wedges except the side quadrilaterals two of them share, its
    /// volume is theirs, and the sub-wedges stay its prism decomposition.
    /// Keeping a shared quadrilateral leaves a face inside the cell; only
    /// this test checks the cell apart from the solver rules of a whole mesh.
    #[test]
    fn polygon_prism_drops_the_shared_sides() {
        // a unit square split into two triangles, extruded by 1
        let base = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let points: Vec<Vec3> = [0., 1.]
            .iter()
            .flat_map(|&z| base.map(|[x, y]| Vec3::new(x, y, z)))
            .collect();
        let pieces = vec![[0, 1, 2, 4, 5, 6], [0, 2, 3, 4, 6, 7]];
        let cell = prism_cell(&points, pieces.clone(), 1);
        let Element::Polyhedron(poly) = &cell.element else {
            panic!("two sub-wedges make a polyhedron");
        };
        assert_eq!(poly.faces.len(), 8);
        assert!(
            poly.faces
                .iter()
                .all(|f| sorted_ring(&f.to_vec()) != vec![0, 2, 4, 6])
        );
        assert!((poly.expected_volume - 1.).abs() < 1e-12);
        assert_eq!(poly.prism.as_ref(), Some(&pieces));
        let shell = verify::cell_shell(&points, &poly.faces.to_vecs());
        assert!(!shell.open && (shell.volume - 1.).abs() < 1e-12);
        // one sub-wedge stays a wedge
        let single = prism_cell(&points, vec![pieces[0]], 1);
        assert!(matches!(single.element, Element::Wedge(_)));
    }

    /// The scaffold of a sphere of radius 10 (all wall) with the moves of
    /// its wall corners onto the sphere, each times `factor`.
    fn sphere_with_lift(factor: f64) -> Scaffold {
        let r = crate::remesh::tests::sphere(0.02);
        let tags = vec![WALL; r.triangles.len()];
        let opts = crate::scaffold::ScaffoldOptions {
            max_size: 4.0,
            ..Default::default()
        };
        let (mut s, _) = crate::scaffold::build(&r.vertices, &r.triangles, &tags, opts).unwrap();
        lift_onto_spheres(&mut s, factor);
        s
    }

    /// Moves the wall corners of every boundary triangle, whose points lie
    /// on a sphere about the origin, onto that sphere, times `factor`.
    fn lift_onto_spheres(s: &mut Scaffold, factor: f64) {
        for (t, _) in &s.boundary {
            let [a, b, c] = t.map(|v| s.points[v]);
            let onto = |x: Vec3| (x * (a.length() / x.length()) - x) * factor;
            s.lift.faces.insert(sorted(*t), onto((a + b + c) / 3.0));
            for (u, v) in edges(*t) {
                let mid = (s.points[u] + s.points[v]) / 2.0;
                s.lift.edges.insert(sorted([u, v]), onto(mid));
            }
        }
    }

    /// Keep rule (SW-18). Invariant: with the moves of the wall corners
    /// (`Scaffold::lift`) the mesh has its wall corners where the moves
    /// put them: the enclosed volume and the wall area are those of the
    /// moved wall (the strict checks of the build compare them), so on a
    /// sphere the volume lost to the flat triangles falls to less than
    /// half, with layers and without. A move that would fold a piece of a
    /// cell is taken back and counted, and the mesh still passes its
    /// checks: here every corner is pushed inward by 40 times its distance
    /// from the sphere, which no thin layer survives. Breaks when a row of
    /// the layers or one side of a cell misses its move (the build then
    /// fails its own checks), or when the fold check is dropped. The
    /// command tests cover the wiring from a STEP file, not folds.
    #[test]
    fn wall_corners_follow_their_moves_and_fold_nowhere() {
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 1000.0;
        for steps in [&[0.05, 0.07][..], &[]] {
            let flat = {
                let mut s = sphere_with_lift(1.0);
                s.lift = WallLift::default();
                build_volume_dual(s, steps).unwrap().0.measurements
            };
            assert_eq!(flat.wall_corners, None);
            let (mesh, _) = build_volume_dual(sphere_with_lift(1.0), steps).unwrap();
            let m = &mesh.measurements;
            let moved = m.wall_corners.as_ref().unwrap();
            assert!(moved.points_moved > 0 && moved.put_back == 0, "{moved:?}");
            assert_eq!(moved.given_up, None);
            assert!(
                exact - m.volume < 0.5 * (exact - flat.volume) && m.volume < exact,
                "{} and {} of {exact}",
                m.volume,
                flat.volume
            );
            assert_eq!(m.solver_rules.failing_cells, 0);
        }
        let (mesh, _) = build_volume_dual(sphere_with_lift(-40.0), &[0.05, 0.07]).unwrap();
        let m = &mesh.measurements;
        let moved = m.wall_corners.as_ref().unwrap();
        assert!(moved.put_back > 0, "{moved:?}");
        assert_eq!(m.solver_rules.failing_cells, 0);
    }

    /// Invariant (CORE-04): the quadrilateral of a corner piece on a face
    /// of its tetrahedron faces out of the tetrahedron, wherever the wall
    /// moved the middles of its edges. Breaks if the winding is read from
    /// the middles again: over a flat tetrahedron a middle moved onto the
    /// exact wall lies beyond the fourth vertex, the quadrilateral turns
    /// inwards, and the part of a split cell with that face is not closed
    /// (2 of 356,672 cells of the heat exchanger with swept tube walls,
    /// which sent the whole mesh back to flat wall faces). No other test
    /// has a flat tetrahedron under a moved middle in a cell that is split.
    #[test]
    fn the_side_of_a_corner_piece_faces_out_whatever_the_wall_moved() {
        let flat = 0.01;
        let mut p = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.3, 0.3, flat),
            Vec3::new(0.5, 0.0, 0.0),
            Vec3::new(1.0 / 3.0, 1.0 / 3.0, 0.0),
            Vec3::new(0.0, 0.5, 0.0),
        ];
        let out = |p: &[Vec3]| {
            let ring = corner_side(p, [0, 1, 2, 3], [4, 5, 6]);
            let normal = (p[ring[1]] - p[ring[0]]).cross(p[ring[2]] - p[ring[0]]);
            (ring, normal.dot(p[3] - p[0]))
        };
        let (plain, side) = out(&p);
        assert!(side < 0.0, "faces the fourth vertex: {plain:?}");
        // the wall lifts the middle of the first edge five times as far as
        // the tetrahedron is high
        p[4].z = 5.0 * flat;
        let (moved, _) = out(&p);
        assert_eq!(moved, plain);
    }

    /// The space between a ball of radius 10 (wall [`WALL`]) and a sphere
    /// of twice its size (wall `WALL + 1`): one prism per triangle, cut
    /// into three tetrahedra, with its wall corners on the spheres.
    fn round_a_ball() -> Scaffold {
        let ball = crate::remesh::tests::sphere(0.02);
        let n = ball.vertices.len();
        let mut s = Scaffold {
            points: ball.vertices.clone(),
            ..Scaffold::default()
        };
        s.points.extend(ball.vertices.iter().map(|&x| x * 2.0));
        for &[a, b, c] in &ball.triangles {
            // out of the fluid: into the ball, and away from it
            s.boundary.push(([a, c, b], WALL));
            s.boundary.push(([a + n, b + n, c + n], WALL + 1));
            // the diagonals of the sides leave the lower number, the same
            // from both sides
            let [u, v, w] = sorted([a, b, c]);
            for t in [
                [u, v, w, w + n],
                [u, v, v + n, w + n],
                [u, u + n, v + n, w + n],
            ] {
                let [x, y, z, h] = t.map(|i| s.points[i]);
                let up = (y - x).cross(z - x).dot(h - x) > 0.0;
                s.tetrahedra
                    .push(if up { t } else { [t[1], t[0], t[2], t[3]] });
            }
        }
        lift_onto_spheres(&mut s, 1.0);
        s
    }

    /// The two sub-wedges per triangle corner of a wall cell of height `h`
    /// on the tip of a cone of slope `slope`: `corners` of the six
    /// triangles round the tip, in this order.
    fn cone(slope: f64, h: f64, corners: &[usize]) -> (Vec<Vec3>, Vec<[usize; 6]>) {
        let at = |k: usize| {
            let a = std::f64::consts::FRAC_PI_3 * k as f64;
            Vec3::new(a.cos(), a.sin(), -slope)
        };
        let (mut p, mut pieces) = (Vec::new(), Vec::new());
        // 0 the tip; per triangle the edge middles and the centre
        p.push(Vec3::ZERO);
        for k in 0..6 {
            p.push(at(k) * 0.5);
            p.push((at(k) + at(k + 1)) * (1.0 / 3.0));
        }
        let below = p.len();
        for i in 0..below {
            p.push(p[i] + Vec3::new(0.0, 0.0, h));
        }
        for &k in corners {
            let (from, centre, to) = (1 + 2 * k, 2 + 2 * k, 1 + 2 * ((k + 1) % 6));
            for [b, c] in [[from, centre], [centre, to]] {
                pieces.push([0, b, c, below, below + b, below + c]);
            }
        }
        (p, pieces)
    }

    /// Keep rule (SW-18). Invariant (MD-24): a wall cell whose centre is
    /// not clearly in front of each of its wall triangles is cut into as
    /// few slices as bring it there, never more than one per triangle
    /// corner; every piece is in one slice, and a slice is one run round
    /// the wall vertex, over the end of the list where the ring is closed
    /// and not where it is open. Breaks when a slice is taken in the order
    /// of the list, which is that of the tetrahedra (its pieces then do not
    /// touch), or when the cut asks only that the centre is not behind (the
    /// solver then divides by a distance near zero). No other test sees the
    /// choice of the slices; the meshes only show a count of cells.
    #[test]
    fn a_wall_cell_is_cut_into_the_fewest_slices_that_keep_their_distance() {
        let least = |p: &[Vec3], pieces: &[[usize; 6]], slice: &[usize]| {
            let (mut volume, mut moment, mut area) = (0.0, Vec3::ZERO, 0.0);
            let normal = |w: &[usize; 6]| (p[w[1]] - p[w[0]]).cross(p[w[2]] - p[w[0]]);
            for &k in slice {
                let x = pieces[k].map(|v| p[v]);
                let v = verify::wedge(x).1;
                volume += v;
                moment = moment + x.iter().fold(Vec3::ZERO, |m, &y| m + y) * (v / 6.0);
                area += normal(&pieces[k]).length() / 2.0;
            }
            let centre = moment / volume;
            (slice.iter())
                .map(|&k| {
                    let n = normal(&pieces[k]);
                    (centre - p[pieces[k][0]]).dot(n) / n.length() * area / volume
                })
                .fold(f64::INFINITY, f64::min)
        };
        let count = |h: f64, corners: &[usize]| {
            let (p, pieces) = cone(0.3, h, corners);
            let Some(cut) = slices(&p, &pieces) else {
                return 1;
            };
            let mut seen: Vec<usize> = cut.iter().flatten().copied().collect();
            seen.sort_unstable();
            assert_eq!(seen, (0..pieces.len()).collect::<Vec<_>>());
            for slice in &cut {
                assert!(least(&p, &pieces, slice) >= LEAST_WALL_DISTANCE);
                for w in slice.windows(2) {
                    assert_eq!(pieces[w[0]][2], pieces[w[1]][1], "one run");
                }
            }
            cut.len()
        };
        // the six triangles as the tetrahedra may list them
        let ring = [3, 0, 5, 1, 4, 2];
        let counts = [1.0, 0.25, 0.15, 0.001].map(|h| count(h, &ring));
        assert_eq!(counts, [1, 2, 3, 6]);
        // half a ring, as at the border of a patch
        let counts = [1.0, 0.15, 0.001].map(|h| count(h, &[1, 0, 2]));
        assert_eq!(counts, [1, 2, 3]);
    }

    /// Keep rule (SW-18). Invariant (MD-24): on a round contact with
    /// another zone every wall column is one polygon prism per layer,
    /// however thin the first layer is, because the pieces of its wall
    /// face are joined into the one face the two cells share; on an outer
    /// wall, where the pieces stay faces, a column whose first centre lies
    /// behind one of them is cut, but into fewer prisms than it has
    /// triangle corners (six to a vertex here). Breaks
    /// when the test for that cut looks at a contact again (on the coarse
    /// heat exchanger with swept tubes it cut 11,361 columns and made
    /// 165,000 of 434,000 cells), or when it is dropped on outer walls. No
    /// other test counts the cells over a contact that bulges into the
    /// fluid: the small assemblies have layers thick enough for both.
    #[test]
    fn a_column_on_a_round_contact_is_not_cut_for_its_wall_triangles() {
        let columns = |joined: bool| {
            let mut s = round_a_ball();
            if joined {
                s.joined.insert(WALL);
            }
            let vertices = s.points.len() / 2;
            let (mesh, _) = build_volume_dual(s, &[0.01, 0.012]).unwrap();
            assert_eq!(mesh.measurements.solver_rules.failing_cells, 0);
            let mut owners: Vec<usize> = (mesh.boundary.iter())
                .filter(|f| f.patch == WALL)
                .map(|f| f.owner)
                .collect();
            owners.sort_unstable();
            owners.dedup();
            (owners.len(), vertices)
        };
        let (at_contact, vertices) = columns(true);
        assert_eq!(at_contact, vertices);
        let (at_wall, _) = columns(false);
        assert!(at_wall > vertices, "{at_wall} of {vertices}");
        assert!(at_wall < 5 * vertices, "{at_wall} of {vertices}");
    }

    /// Four tetrahedra round the edge ab; the shell triangle abc ends at
    /// the free edge ab.
    fn fan() -> Scaffold {
        let v = |x, y, z| Vec3::new(x, y, z);
        let (a, b, c, d, e, f) = (0, 1, 2, 3, 4, 5);
        let tetrahedra = vec![[a, b, c, d], [a, b, d, f], [a, b, f, e], [a, b, e, c]];
        let boundary = [
            [a, c, d],
            [b, c, d],
            [a, d, f],
            [b, d, f],
            [a, f, e],
            [b, f, e],
            [a, e, c],
            [b, e, c],
        ]
        .into_iter()
        .map(|t| (t, 1))
        .collect();
        Scaffold {
            points: vec![
                v(0., 0., 0.),
                v(1., 0., 0.),
                v(0.5, 1., 0.),
                v(0.5, 0., 1.),
                v(0.5, 0., -1.),
                v(0.5, -1., 0.),
            ],
            boundary,
            tetrahedra,
            shells: vec![([a, b, c], 0)],
            ..Scaffold::default()
        }
    }

    #[test]
    fn crack_doubles_the_shell_and_keeps_its_free_edge() {
        let (s, stats) = crack_shells(fan(), &[(7, 8)]).unwrap();
        assert_eq!(
            (stats.shell_triangles, stats.copies, stats.single_nodes),
            (1, 1, 2)
        );
        assert_eq!(s.twins, vec![(6, 2)]);
        assert_eq!(s.points[6], s.points[2]);
        assert!(s.shells.is_empty());
        assert_eq!(s.shell_sides, vec![(7, 8)]);
        // the tetrahedra above and below the shell now share the free edge only
        let shared = s.tetrahedra[0]
            .iter()
            .filter(|v| s.tetrahedra[3].contains(v))
            .count();
        assert_eq!(shared, 2);
        // every boundary face lies on one tetrahedron, both shell sides too
        assert_eq!(s.boundary.len(), 10);
        for (t, _) in &s.boundary {
            assert!(
                s.tetrahedra
                    .iter()
                    .any(|tet| t.iter().all(|v| tet.contains(v))),
                "{t:?}"
            );
        }
        let sides: Vec<_> = s.boundary[8..].iter().map(|b| b.1).collect();
        assert_eq!(sides, vec![7, 8]);
        // the front side faces away from the tetrahedron it bounds
        for (t, _) in &s.boundary[8..] {
            let owner = s
                .tetrahedra
                .iter()
                .find(|tet| t.iter().all(|v| tet.contains(v)))
                .unwrap();
            let apex = owner.iter().find(|v| !t.contains(v)).unwrap();
            let [a, b, c] = t.map(|n| s.points[n]);
            assert!((b - a).cross(c - a).dot(s.points[*apex] - a) < 0.0);
        }
    }

    #[test]
    fn crack_refuses_a_shell_on_the_fluid_boundary() {
        let mut s = fan();
        s.tetrahedra.pop();
        let e = crack_shells(s, &[(7, 8)]).unwrap_err();
        assert!(e.contains("not inside the fluid"), "{e}");
    }

    /// Keep: the corner pieces and the fine boundary triangles of a
    /// scaffold vertex lie side by side in two tables for the whole
    /// scaffold, those of a vertex in the order of its tetrahedra and of
    /// the boundary triangles, and a piece owns no memory of its own. The
    /// parts of a split cell are positions among the pieces of their
    /// vertex and the split rules walk them in that order, so another
    /// order gives other cells. A list per vertex with three lists per
    /// piece was 3 kB for every tetrahedron: a quarter of the 3.4 GB of
    /// the coarse heat exchanger, and with it the default sizes did not
    /// fit a 15 GB machine. No other test looks at the order of the
    /// pieces or at what one of them holds.
    #[test]
    fn the_pieces_of_a_vertex_lie_side_by_side_in_the_order_of_its_tetrahedra() {
        fn volumes(d: &Duals, v: usize) -> Vec<f64> {
            d.cell(v).corners.iter().map(|c| c.volume).collect()
        }
        fn patches(d: &Duals, v: usize) -> Vec<usize> {
            d.cell(v).boundary.iter().map(|f| f.1).collect()
        }
        let tetrahedra = [[0, 1, 2, 3], [1, 2, 3, 4], [0, 2, 3, 4]];
        let mut d = Duals::new(5, &tetrahedra);
        assert_eq!(d.len(), 5);
        assert_eq!(d.first, [0, 2, 4, 7, 10, 12]);
        assert_eq!(d.corners.len(), 12);
        // as the build fills them: the next free piece of each vertex
        let mut filled = [0usize; 5];
        for (index, t) in tetrahedra.iter().enumerate() {
            for &v in t {
                d.corners[d.first[v] + filled[v]].volume = index as f64;
                filled[v] += 1;
            }
        }
        assert_eq!(volumes(&d, 0), [0., 2.]);
        assert_eq!(volumes(&d, 1), [0., 1.]);
        assert_eq!(volumes(&d, 2), [0., 1., 2.]);
        assert_eq!(volumes(&d, 4), [1., 2.]);
        // no boundary yet: every vertex has an empty list
        assert!((0..5).all(|v| d.cell(v).boundary.is_empty()));
        let at = |v: usize, patch: usize| (v, ([v, 0, 0], patch, [0, 0, 0]));
        d.set_boundary(&[at(2, 7), at(0, 8), at(2, 9), at(4, 3), at(2, 1)]);
        assert_eq!(patches(&d, 2), [7, 9, 1]);
        assert_eq!(patches(&d, 0), [8]);
        assert_eq!(patches(&d, 4), [3]);
        assert!(patches(&d, 1).is_empty() && patches(&d, 3).is_empty());
        assert!(d.cell(2).boundary.iter().all(|f| f.0[0] == 2));
        // a change through `cell_mut` is a change of the table
        let (pieces, boundary) = d.cell_mut(2);
        assert_eq!(boundary.len(), 3);
        pieces[1].volume = 5.;
        assert_eq!(volumes(&d, 2), [0., 5., 2.]);
        assert_eq!(volumes(&d, 3), [0., 1., 2.]);
        // a piece is plain data of a fixed size
        fn plain<T: Copy>() {}
        plain::<Corner>();
        assert!(std::mem::size_of::<Corner>() <= 176);
    }

    /// Invariant: a corner piece gives back the quadrilaterals, the
    /// vertices across and the tetrahedron faces it was given, although it
    /// keeps them as 32 bit numbers, and its points come with those of the
    /// three dual quadrilaterals first.
    ///
    /// Broken by: a face stored at the place of another, a key of a side
    /// compared in part only, the points of the sides left out.
    ///
    /// Not caught elsewhere: the mesh tests would only show cells that do
    /// not close, with no hint at the piece.
    #[test]
    fn a_corner_piece_gives_back_what_it_was_given() {
        let mut piece = Corner::default();
        let quads = [
            [10, 11, 12, 13],
            [20, 21, 22, 23],
            [30, 31, 32, 3_000_000_000],
        ];
        for (at, quad) in quads.into_iter().enumerate() {
            piece.set_face(at, quad, 100 + at);
        }
        let sides = [
            ([1, 2, 3], [40, 41, 42, 43]),
            ([1, 2, 4], [50, 51, 52, 53]),
            ([1, 3, 4], [60, 61, 62, 63]),
        ];
        for (at, (key, quad)) in sides.into_iter().enumerate() {
            piece.set_side(at, key, quad);
        }
        assert_eq!(piece.faces(), quads);
        assert_eq!(piece.towards(), [100, 101, 102]);
        assert_eq!(piece.sides(), sides);
        assert!(piece.has_side(&[1, 2, 4]) && piece.has_side(&[1, 3, 4]));
        assert!(!piece.has_side(&[1, 2, 5]) && !piece.has_side(&[2, 2, 4]));
        let points: Vec<usize> = piece.points().collect();
        let given: Vec<usize> = quads
            .iter()
            .chain(sides.iter().map(|(_, quad)| quad))
            .flatten()
            .copied()
            .collect();
        assert_eq!(points, given);
    }

    /// Invariant: the sub-wedges of a layer cell are read from the cell: a
    /// wedge is its own, a polygon prism has those it was made of, in their
    /// order. The split of a failing prism takes them from there.
    ///
    /// Broken by: a polygon prism that loses or reorders its sub-wedges,
    /// `layer_pieces` reading something else than the cell's own prism.
    ///
    /// Not caught elsewhere: a failing polygon prism is rare (a few hundred
    /// of 300,000 on the heat exchanger); the fast mesh tests need none.
    #[test]
    fn the_sub_wedges_of_a_layer_cell_are_those_it_was_made_of() {
        // a column over the square 0 1 2 3 with centre 4, top 5 to 9
        let points: Vec<Vec3> = [(0., 0.), (1., 0.), (1., 1.), (0., 1.), (0.5, 0.5)]
            .iter()
            .flat_map(|&(x, y)| [Vec3::new(x, y, 0.), Vec3::new(x, y, 1.)])
            .collect();
        // point of corner k: 2 k below, 2 k + 1 above
        let wedge = |a: usize, b: usize| [2 * a, 2 * b, 8, 2 * a + 1, 2 * b + 1, 9];
        let pieces = vec![wedge(0, 1), wedge(1, 2), wedge(2, 3), wedge(3, 0)];
        let one = prism_cell(&points, vec![pieces[0]], 2);
        assert_eq!(layer_pieces(&one.element), vec![pieces[0]]);
        let four = prism_cell(&points, pieces.clone(), 2);
        assert!(matches!(four.element, Element::Polyhedron(_)));
        assert_eq!(layer_pieces(&four.element), pieces);
        let two = prism_cell(&points, pieces[2..].to_vec(), 2);
        assert_eq!(layer_pieces(&two.element), pieces[2..].to_vec());
        assert!(layer_pieces(&Element::Tet([0, 2, 4, 9])).is_empty());
    }
}
