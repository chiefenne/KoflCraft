//! The cells of a thin solid that is swept (MD-24): one column of prisms
//! over every point of its start end, through the thickness in `layers`
//! cells.
//!
//! The surface of such a solid is made by
//! [`crate::assembly_sweep::sweep_walls`]: its far end carries the image
//! of the triangles of its start end, and its side faces are strips of
//! quadrilaterals, one per rim edge and layer, each cut by a diagonal. A
//! neighbour meshed from the tetrahedral scaffold cuts every triangle of
//! that surface into six small triangles (corner, edge middle, centre:
//! `Subdivision::split`), and lists each as a face of the cell at the
//! corner. The cells here list the same small triangles, so the two join
//! face by face:
//!
//! - the cell at a start point and layer `k` is the prism over the dual
//!   polygon of that point (the small triangles round it) between row `k`
//!   and row `k + 1`; the rows between the two ends are straight
//!   interpolations of the ends, point by point;
//! - on a strip, the cell of the left rim point takes the small triangles
//!   at its two corners of the quadrilateral, the cell of the right rim
//!   point the others; the face between the two cells follows the line
//!   that parts them: edge middle, centre of the lower triangle, middle of
//!   the diagonal, centre of the upper triangle, edge middle. With the two
//!   centres on the straight line between the edge middles (the caller
//!   moves them there, see [`Corners`]) that face is flat.
use super::*;
use std::collections::{BTreeMap, HashMap, HashSet};

/// One quadrilateral of a side strip, as the surface mesh has it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StripQuad {
    /// The rim edge of the start end it stands on.
    pub edge: [usize; 2],
    /// Its layer, from 0 at the start end.
    pub layer: usize,
    /// Its two triangles, wound out of the solid.
    pub triangles: [[usize; 3]; 2],
    /// The patch of its faces.
    pub patch: usize,
}

/// The surface of one swept solid. Vertices are indices into the points
/// given with it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SweptSolid {
    /// The triangles of the start end, wound out of the solid, each with
    /// the patch of its faces.
    pub start: Vec<([usize; 3], usize)>,
    /// The patch of the far triangle over each start triangle.
    pub far_patch: Vec<usize>,
    /// For every vertex of the start end its points through the
    /// thickness: on the rim one per row (`layers + 1`, the vertices of
    /// the strips), inside the two ends only.
    pub columns: BTreeMap<usize, Vec<usize>>,
    pub layers: usize,
    /// The strips: for every rim edge and layer one quadrilateral.
    pub strips: Vec<StripQuad>,
}

/// Where the corners of the cell faces lie on the surface: the middle of
/// a surface edge and the centre of a surface triangle, by their sorted
/// vertices, where they are not the plain middle and centroid (the moves
/// onto the exact wall of [`WallLift`], and the centres of strip
/// triangles moved onto the middle line of their quadrilateral).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Corners {
    pub edges: HashMap<[usize; 2], Vec3>,
    pub faces: HashMap<[usize; 3], Vec3>,
    /// The cell of a neighbour across every small triangle of the surface
    /// that has one, by any number that tells the cells of the neighbours
    /// apart. The hand-off joins the small triangles a cell shares with
    /// one cell across into one polygon, so the cells are judged with
    /// them joined, and a column whose cells fail so is cut into sectors
    /// (see [`build`]).
    pub across: HashMap<Piece, usize>,
}

/// One of the six small triangles of a surface triangle: the triangle by
/// its sorted vertices, the vertex the small triangle lies at, and the
/// other vertex of the edge whose middle it has.
pub type Piece = ([usize; 3], usize, usize);

/// The cells of one swept solid, with points of their own.
pub struct Block {
    pub points: Vec<Vec3>,
    pub cells: Vec<Cell>,
    /// Every face on the solid's surface, owned by a cell of the block.
    pub boundary: Vec<BoundaryFace>,
    /// Which small triangle of the surface every face of `boundary` is.
    pub pieces: Vec<Option<Piece>>,
    /// The cell across every face of `boundary`, as [`Corners::across`]
    /// names it.
    pub across: Vec<Option<usize>>,
    pub volume: f64,
    /// How many columns were cut into sectors (see `sectors`), and how
    /// many cells the block has more for it.
    pub columns_cut: usize,
    pub cells_from_cuts: usize,
}

/// The angle between a face and the line between the centres of its two
/// cells above which solvers count the face as steep, degrees.
pub const STEEP: f64 = 70.0;

/// What [`Block::check`] measured.
pub struct BlockCheck {
    /// The rules on the block alone, the faces a cell shares with one
    /// cell across joined into one polygon as the hand-off joins them.
    /// Its largest angles include the faces on the surface, which
    /// overstates them for a flat cell: see `inner_non_orthogonality`.
    pub solver_rules: verify::SolverRules,
    /// The largest angle between a face two cells of the block share and
    /// the line between their centres, degrees.
    pub inner_non_orthogonality: f64,
    /// How many of those faces are above [`STEEP`] degrees.
    pub inner_faces_above_70: usize,
    pub minimum_volume: f64,
    /// Boundary area of every patch id, indexed by id - 1.
    pub areas: Vec<f64>,
}

impl Block {
    /// The checks of a block on its own, its surface as boundary: every
    /// cell passes the solver rules with its faces to one cell across
    /// joined as the hand-off joins them, every inner face is used by two
    /// cells in opposite order, every surface face by its owner, every
    /// volume is positive. `patches` is the number of patch ids.
    pub fn check(&self, patches: usize) -> Result<BlockCheck, String> {
        let c = verify::check_edited_joined(
            &self.points,
            &self.cells,
            &self.boundary,
            &self.across,
            patches,
        )?;
        let (inner_non_orthogonality, inner_faces_above_70) = self.inner_non_orthogonality();
        Ok(BlockCheck {
            solver_rules: c.solver_rules,
            inner_non_orthogonality,
            inner_faces_above_70,
            minimum_volume: c.minimum_volume,
            areas: c.areas,
        })
    }

    /// The largest angle at a face two cells of the block share, and
    /// how many such faces are above [`STEEP`] degrees. A face is all
    /// the rings the two cells share, as the solver file has it.
    fn inner_non_orthogonality(&self) -> (f64, usize) {
        let p = &self.points;
        let area = |ring: &[usize]| {
            let o = p[ring[0]];
            (1..ring.len() - 1).fold(Vec3::ZERO, |s, k| {
                s + (p[ring[k]] - o).cross(p[ring[k + 1]] - o) * 0.5
            })
        };
        // the centre of every cell, from the pyramids over its faces
        let centres: Vec<Vec3> = (self.cells.iter())
            .map(|cell| {
                let Element::Polyhedron(poly) = &cell.element else {
                    return Vec3::ZERO;
                };
                let n = poly.nodes.len().max(1) as f64;
                let o = poly.nodes.iter().fold(Vec3::ZERO, |s, &v| s + p[v]) / n;
                let (mut volume, mut moment) = (0.0, Vec3::ZERO);
                for ring in poly.faces.iter() {
                    for k in 1..ring.len().saturating_sub(1) {
                        let [a, b, c] = [ring.at(0), ring.at(k), ring.at(k + 1)].map(|v| p[v]);
                        let v = (a - o).dot((b - o).cross(c - o));
                        volume += v;
                        moment = moment + (o + a + b + c) * (0.25 * v);
                    }
                }
                if volume > 0.0 { moment / volume } else { o }
            })
            .collect();
        // the rings two cells share are one face in the solver file (the
        // hand-off joins them), so their areas are summed per pair of
        // cells: wound out of the later cell, the earlier lies behind
        let mut first: HashMap<Vec<usize>, usize> = HashMap::new();
        let mut shared: BTreeMap<(usize, usize), Vec3> = BTreeMap::new();
        for (id, cell) in self.cells.iter().enumerate() {
            let Element::Polyhedron(poly) = &cell.element else {
                continue;
            };
            for ring in poly.faces.iter() {
                let ring = &ring.to_vec();
                let mut key = ring.clone();
                key.sort_unstable();
                let Some(other) = first.insert(key, id) else {
                    continue;
                };
                let sum = shared.entry((other, id)).or_insert(Vec3::ZERO);
                *sum = *sum + area(ring);
            }
        }
        let (mut worst, mut steep) = (0.0f64, 0usize);
        for (&(other, id), &n) in &shared {
            let d = centres[other] - centres[id];
            let (ln, ld) = (n.length(), d.length());
            if ln > 0.0 && ld > 0.0 {
                let cosine = (n.dot(d) / (ln * ld)).clamp(-1.0, 1.0);
                let angle = cosine.acos().to_degrees();
                worst = worst.max(angle);
                steep += usize::from(angle > STEEP);
            }
        }
        (worst, steep)
    }

    /// Add the block's points, cells and surface faces to `mesh`, and
    /// what `check` measured to its measurements. The points are new
    /// ones: a weld joins them to the neighbours'.
    pub fn append_to(self, mesh: &mut DuctMesh, check: &BlockCheck) {
        let (points, cells) = (mesh.points.len(), mesh.cells.len());
        mesh.points.extend(self.points);
        for mut cell in self.cells {
            if let Element::Polyhedron(p) = &mut cell.element {
                p.nodes.iter_mut().for_each(|v| *v += points);
                p.faces.renumber(|v| v + points);
            }
            mesh.cells.push(cell);
        }
        for mut face in self.boundary {
            face.nodes.iter_mut().for_each(|v| *v += points);
            face.owner += cells;
            mesh.boundary.push(face);
        }
        let m = &mut mesh.measurements;
        m.volume += self.volume;
        m.minimum_volume = m.minimum_volume.min(check.minimum_volume);
        if m.areas.len() < check.areas.len() {
            m.areas.resize(check.areas.len(), 0.0);
        }
        for (sum, a) in m.areas.iter_mut().zip(&check.areas) {
            *sum += a;
        }
        let (r, s) = (&mut m.solver_rules, &check.solver_rules);
        r.cells += s.cells;
        r.failing_cells += s.failing_cells;
        r.open_cells += s.open_cells;
        r.nonpositive_volume += s.nonpositive_volume;
        r.negative_pyramids += s.negative_pyramids;
        r.faces_turned_away += s.faces_turned_away;
        r.tangled_cells += s.tangled_cells;
        r.maximum_non_orthogonality =
            (r.maximum_non_orthogonality).max(check.inner_non_orthogonality);
    }
}

fn sorted2(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

fn sorted3(mut t: [usize; 3]) -> [usize; 3] {
    t.sort_unstable();
    t
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Key {
    /// A vertex of the surface.
    Vertex(usize),
    /// The middle of a surface edge.
    Edge([usize; 2]),
    /// The centre of a surface triangle.
    Face([usize; 3]),
    /// A point of an inner column between the ends: start vertex, row.
    Column(usize, usize),
    /// The middle of a start edge at a row between the ends.
    Middle([usize; 2], usize),
    /// The centre of a start triangle at a row between the ends.
    Centre(usize, usize),
}

struct Builder<'a> {
    surface: &'a [Vec3],
    solid: &'a SweptSolid,
    corners: &'a Corners,
    /// Rim edges of the start end.
    rim: HashMap<[usize; 2], ()>,
    ids: HashMap<Key, usize>,
    points: Vec<Vec3>,
    /// What every point is.
    keys: Vec<Key>,
}

impl Builder<'_> {
    fn node(&mut self, key: Key, at: impl FnOnce(&mut Self) -> Vec3) -> usize {
        if let Some(&i) = self.ids.get(&key) {
            return i;
        }
        let x = at(self);
        let i = self.points.len();
        self.points.push(x);
        self.keys.push(key);
        self.ids.insert(key, i);
        i
    }
    /// The small triangle of the surface a face on it is.
    fn piece(&self, nodes: &[usize]) -> Option<Piece> {
        let (mut vertex, mut edge, mut face) = (None, None, None);
        for &i in nodes {
            match self.keys[i] {
                Key::Vertex(v) => vertex = Some(v),
                Key::Edge(e) => edge = Some(e),
                Key::Face(t) => face = Some(t),
                _ => return None,
            }
        }
        let (v, e) = (vertex?, edge?);
        Some((face?, v, if e[0] == v { e[1] } else { e[0] }))
    }
    fn edge_at(&self, e: [usize; 2]) -> Vec3 {
        (self.corners.edges.get(&e).copied())
            .unwrap_or((self.surface[e[0]] + self.surface[e[1]]) * 0.5)
    }
    fn face_at(&self, t: [usize; 3]) -> Vec3 {
        (self.corners.faces.get(&t).copied())
            .unwrap_or((self.surface[t[0]] + self.surface[t[1]] + self.surface[t[2]]) / 3.0)
    }
    /// The surface vertex of start vertex `v` at `row`, where it has one.
    fn on_surface(&self, v: usize, row: usize) -> Option<usize> {
        let column = &self.solid.columns[&v];
        let n = self.solid.layers;
        if row == 0 {
            column.first().copied()
        } else if row == n {
            column.last().copied()
        } else if column.len() == n + 1 {
            Some(column[row])
        } else {
            None
        }
    }
    fn share(&self, row: usize) -> f64 {
        row as f64 / self.solid.layers as f64
    }
    fn vertex(&mut self, v: usize, row: usize) -> usize {
        match self.on_surface(v, row) {
            Some(s) => self.node(Key::Vertex(s), |b| b.surface[s]),
            None => self.node(Key::Column(v, row), |b| {
                let column = &b.solid.columns[&v];
                let (from, to) = (b.surface[column[0]], b.surface[column[column.len() - 1]]);
                from + (to - from) * b.share(row)
            }),
        }
    }
    fn middle(&mut self, a: usize, b: usize, row: usize) -> usize {
        let n = self.solid.layers;
        let end = row == 0 || row == n || self.rim.contains_key(&sorted2(a, b));
        if let (true, Some(x), Some(y)) = (end, self.on_surface(a, row), self.on_surface(b, row)) {
            let e = sorted2(x, y);
            return self.node(Key::Edge(e), |s| s.edge_at(e));
        }
        self.node(Key::Middle(sorted2(a, b), row), |s| {
            let (from, to) = (s.middle(a, b, 0), s.middle(a, b, n));
            s.points[from] + (s.points[to] - s.points[from]) * s.share(row)
        })
    }
    fn centre(&mut self, t: usize, row: usize) -> usize {
        let n = self.solid.layers;
        let tri = self.solid.start[t].0;
        if row == 0 || row == n {
            let [Some(a), Some(b), Some(c)] = tri.map(|v| self.on_surface(v, row)) else {
                // every column has its two ends
                return usize::MAX;
            };
            let key = sorted3([a, b, c]);
            return self.node(Key::Face(key), |s| s.face_at(key));
        }
        self.node(Key::Centre(t, row), |s| {
            let (from, to) = (s.centre(t, 0), s.centre(t, n));
            s.points[from] + (s.points[to] - s.points[from]) * s.share(row)
        })
    }
    /// The six small triangles of surface triangle `t`, as
    /// `Subdivision::split` cuts it, each with its corner vertex.
    fn small(&mut self, t: [usize; 3]) -> [(usize, [usize; 3]); 6] {
        let key = sorted3(t);
        let f = self.node(Key::Face(key), |s| s.face_at(key));
        let v = t.map(|x| self.node(Key::Vertex(x), |s| s.surface[x]));
        let m: [usize; 3] = std::array::from_fn(|j| {
            let e = sorted2(t[j], t[(j + 1) % 3]);
            self.node(Key::Edge(e), |s| s.edge_at(e))
        });
        std::array::from_fn(|i| {
            let j = i / 2;
            if i % 2 == 0 {
                (t[j], [v[j], m[j], f])
            } else {
                (t[j], [v[j], f, m[(j + 2) % 3]])
            }
        })
    }
}

/// A corner of the dual polygon of a start point, other than the point:
/// the middle of its edge to another start vertex, or the centre of a
/// start triangle.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Cut {
    Middle(usize),
    Centre(usize),
}

/// A part of the dual polygon of a start point between two of its
/// corners, seen from the point.
struct Sector {
    /// The corners of start triangles at the point (triangle, corner),
    /// each with which of its two small triangles lie in the sector: the
    /// one from the first edge middle to the centre, the one from the
    /// centre to the second edge middle.
    corners: Vec<(usize, usize, [bool; 2])>,
    /// The polygon corners where the sector begins and ends, where another
    /// sector lies beside it there.
    cuts: [Option<Cut>; 2],
}

impl Builder<'_> {
    fn cut_node(&mut self, v: usize, cut: Cut, row: usize) -> usize {
        match cut {
            Cut::Middle(other) => self.middle(v, other, row),
            Cut::Centre(t) => self.centre(t, row),
        }
    }
}

/// Whether the fan of the polygon `ring` from the average of its corners
/// folds over (a triangle of the fan is turned against the polygon), and
/// whether the polygon is curved. A solver takes a face as that fan
/// (`crate::tangle`): folded in a plane it still covers the face, folded
/// on a curved face it passes through itself.
fn fan_folds(points: &[Vec3], ring: &[usize]) -> (bool, bool) {
    let g = ring.iter().fold(Vec3::ZERO, |s, &i| s + points[i]) / ring.len() as f64;
    let term = |k: usize| (points[ring[k]] - g).cross(points[ring[(k + 1) % ring.len()]] - g);
    let normal = (0..ring.len()).fold(Vec3::ZERO, |s, k| s + term(k));
    let folded = (0..ring.len()).any(|k| term(k).dot(normal) <= 0.0);
    let (length, size) = (
        normal.length(),
        ring.iter()
            .map(|&i| (points[i] - g).length())
            .fold(0.0, f64::max),
    );
    let curved = length > 0.0
        && ring
            .iter()
            .any(|&i| ((points[i] - g).dot(normal) / length).abs() > 1e-6 * size);
    (folded, curved)
}

/// Whether every side of the polygon `ring` is seen from the front from
/// its centre of area: the cell over it then has every side face turned
/// away from its own centre, as the solver rules ask.
fn seen_from_centre(points: &[Vec3], ring: &[usize]) -> bool {
    let g = ring.iter().fold(Vec3::ZERO, |s, &i| s + points[i]) / ring.len() as f64;
    let at = |k: usize| points[ring[k % ring.len()]];
    let (mut normal, mut moment, mut area) = (Vec3::ZERO, Vec3::ZERO, 0.0);
    for k in 0..ring.len() {
        normal = normal + (at(k) - g).cross(at(k + 1) - g);
    }
    for k in 0..ring.len() {
        let a = (at(k) - g).cross(at(k + 1) - g).dot(normal);
        moment = moment + (g + at(k) + at(k + 1)) * (a / 3.0);
        area += a;
    }
    if area.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return false;
    }
    let c = moment / area;
    (0..ring.len()).all(|k| (at(k) - c).cross(at(k + 1) - c).dot(normal) > 0.0)
}

/// The sectors to build the column of start point `v` from, where the
/// one column over its whole dual polygon will not do: the solver's fan
/// of that polygon folds over on a row that is curved (a point of a tube
/// wall whose triangles leave its polygon with a corner turned in), so
/// the faces between the cells of the column would pass through
/// themselves. The polygon is cut from the point to its corners into the
/// fewest sectors whose fans do not fold on any row, two of like size
/// where two will do. With `most` no sector takes more halves of
/// corners than that: with two, the two small triangles of one corner of
/// a start triangle, which a cell of a neighbour that lies on a part of
/// the polygon only meets in one piece, where it could meet a larger
/// sector that goes round it on both sides in two, which no face between
/// two cells can be. With `force` the column is cut whatever its fans
/// do (its cells as built break a solver rule). `None`: the one column
/// stands. With `fails` (the cells of the column break a solver rule on
/// their own) a curved column is cut also where its fans do not fold.
fn sectors(
    b: &mut Builder,
    v: usize,
    corners_of: &[(usize, usize)],
    on_rim: bool,
    force: bool,
    most: Option<usize>,
    fails: bool,
) -> Option<Vec<Sector>> {
    let n = b.solid.layers;
    // the corners in their order round the point: each triangle runs
    // from its edge to x to its edge to y, the next one starts at y
    let by_x: HashMap<usize, (usize, usize)> = (corners_of.iter())
        .map(|&(ti, j)| (b.solid.start[ti].0[(j + 1) % 3], (ti, j)))
        .collect();
    let ys: std::collections::HashSet<usize> = (corners_of.iter())
        .map(|&(ti, j)| b.solid.start[ti].0[(j + 2) % 3])
        .collect();
    let first = if on_rim {
        *corners_of
            .iter()
            .find(|&&(ti, j)| !ys.contains(&b.solid.start[ti].0[(j + 1) % 3]))?
    } else {
        *corners_of.iter().min()?
    };
    let mut ordered = vec![first];
    while ordered.len() < corners_of.len() {
        let (ti, j) = ordered[ordered.len() - 1];
        ordered.push(*by_x.get(&b.solid.start[ti].0[(j + 2) % 3])?);
    }
    // the corners of the polygon in that order: half `i` of the polygon
    // lies between corner `i` and corner `i + 1`
    let m = ordered.len();
    let mut ring: Vec<Cut> = Vec::with_capacity(2 * m + 1);
    for &(ti, j) in &ordered {
        let t = b.solid.start[ti].0;
        ring.push(Cut::Middle(t[(j + 1) % 3]));
        ring.push(Cut::Centre(ti));
    }
    let (ti, j) = ordered[m - 1];
    ring.push(Cut::Middle(b.solid.start[ti].0[(j + 2) % 3]));
    let halves = 2 * m;
    // the nodes of every row
    let rows: Vec<(usize, Vec<usize>)> = (0..=n)
        .map(|row| {
            let at = b.vertex(v, row);
            let nodes = ring.iter().map(|&c| b.cut_node(v, c, row)).collect();
            (at, nodes)
        })
        .collect();
    // the polygon of the halves `from..to` (counted on round the point)
    let polygon = |row: &(usize, Vec<usize>), from: usize, to: usize| -> Vec<usize> {
        let mut out = Vec::with_capacity(to - from + 2);
        if on_rim || to - from < halves {
            out.push(row.0);
        }
        let last = if !on_rim && to - from == halves {
            to - 1
        } else {
            to
        };
        out.extend((from..=last).map(|i| row.1[if on_rim { i } else { i % halves }]));
        out
    };
    let whole: Vec<(bool, bool)> = (rows.iter())
        .map(|r| fan_folds(&b.points, &polygon(r, 0, halves)))
        .collect();
    if !force
        && !whole
            .iter()
            .any(|&(folded, curved)| (folded || fails) && curved)
    {
        return None;
    }
    let fine = |from: usize, to: usize| {
        rows.iter().all(|r| {
            let ring = polygon(r, from, to);
            !fan_folds(&b.points, &ring).0 && seen_from_centre(&b.points, &ring)
        })
    };
    // two sectors of like size where two will do
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    let mut best = 0;
    let starts = if on_rim { 1 } else { halves };
    for a in 0..if most.is_some() { 0 } else { starts } {
        for c in a + 1..a + halves {
            let (one, other) = if on_rim {
                ((0, c), (c, halves))
            } else {
                ((a, c), (c, a + halves))
            };
            let least = (one.1 - one.0).min(other.1 - other.0);
            if least > best && fine(one.0, one.1) && fine(other.0, other.1) {
                best = least;
                ranges = vec![one, other];
            }
        }
    }
    if ranges.is_empty() {
        // else as few as it takes, each grown while its fan holds; one
        // half alone is a triangle
        let mut from = 0;
        while from < halves {
            let mut to = from + 1;
            while to < halves && most.is_none_or(|m| to - from < m) && fine(from, to + 1) {
                to += 1;
            }
            ranges.push((from, to));
            from = to;
        }
    }
    Some(
        (ranges.iter())
            .map(|&(from, to)| {
                let mut corners: Vec<(usize, usize, [bool; 2])> = Vec::new();
                for i in from..to {
                    let (ti, j) = ordered[(i % halves) / 2];
                    match corners.last_mut() {
                        Some(last) if (last.0, last.1) == (ti, j) => last.2[i % 2] = true,
                        _ => {
                            let mut has = [false; 2];
                            has[i % 2] = true;
                            corners.push((ti, j, has));
                        }
                    }
                }
                // no sector lies beyond the two rim edges of a rim point
                let open = |end: usize| on_rim && (end == 0 || end == halves);
                Sector {
                    corners,
                    cuts: [
                        (!open(from)).then(|| ring[from % halves]),
                        (!open(to)).then(|| ring[to % halves]),
                    ],
                }
            })
            .collect(),
    )
}

/// The volume of the wedge between two small triangles, `low` wound out
/// of it.
fn wedge_volume(p: &[Vec3], low: [usize; 3], high: [usize; 3]) -> f64 {
    let w = [low[0], low[2], low[1], high[0], high[2], high[1]];
    verify::wedge(w.map(|i| p[i])).1
}

/// Build the cells of `solid`, whose vertices are indices into `surface`.
/// Refuses a surface that is not a sweep: a start edge with more than two
/// triangles, a rim edge without its strip, a column of the wrong length.
///
/// The columns whose cells break a solver rule in the block as the
/// hand-off will write it (a side face its cell's centre sees from
/// behind, where the polygon has a corner turned in; the faces to one
/// cell across, joined into one polygon, that fold over or are no one
/// polygon) are cut into sectors and the block is built again: first
/// into the fewest sectors, then into sectors of one corner of a start
/// triangle each, then into its halves, each a prism over one small
/// triangle, whose faces on the two ends are flat. A joined face that
/// folds can tangle the cell across and not the one here, so `beside`
/// answers the cells of a block across which a cell of a neighbour fails
/// (see [`Beside`]); their columns are cut in the same way.
pub fn build(
    surface: &[Vec3],
    solid: &SweptSolid,
    corners: &Corners,
    beside: &mut dyn FnMut(&Block) -> Vec<usize>,
) -> Result<Block, String> {
    let mut cut: HashMap<usize, Cutting> = HashMap::new();
    loop {
        let (block, start_of) = build_columns(surface, solid, corners, &cut)?;
        let failing: HashSet<usize> = verify::failing_cells_joined(
            &block.points,
            &block.cells,
            &block.boundary,
            &block.across,
        )
        .unwrap_or_default()
        .into_iter()
        .chain(beside(&block))
        .filter_map(|c| start_of.get(c).copied())
        .collect();
        let mut finer = false;
        for v in failing {
            let next = match cut.get(&v) {
                None => Cutting::Fewest,
                Some(Cutting::Fewest) => Cutting::Most(2),
                Some(Cutting::Most(2)) => Cutting::Most(1),
                Some(Cutting::Most(_)) => continue,
            };
            cut.insert(v, next);
            finer = true;
        }
        // what still fails with every failing column cut to its halves
        // is left to the check of the block
        if !finer {
            return Ok(block);
        }
    }
}

/// The cells of a mesh that lie beside the blocks added to it, judged as
/// the hand-off will write them: with the faces a cell shares with one
/// cell of a block joined into one polygon. The points of a block are
/// not those of the mesh, so the faces on a block stay boundary faces
/// here, each with the name of the cell across.
pub struct Beside {
    table: verify::FaceTable,
}

impl Beside {
    pub fn new(cells: &[Cell]) -> Result<Self, String> {
        Ok(Self {
            table: verify::FaceTable::new(cells)?,
        })
    }

    /// The cells from `from` on were added to the mesh.
    pub fn add(&mut self, cells: &[Cell], from: usize) {
        for (id, cell) in cells.iter().enumerate().skip(from) {
            self.table.update(id, &cell.element, true);
        }
    }

    /// Boundary face `ring` lies on a side behind which the cells of a
    /// block will lie: the faces of one cell on one side are judged as
    /// one polygon where they make one.
    pub fn join_side(&mut self, ring: &[usize], side: usize) {
        self.table.join(ring, side);
    }

    /// Boundary face `ring` is shared with the cell `name` of a block,
    /// any number that tells the cells of the blocks apart.
    pub fn join_cell(&mut self, ring: &[usize], name: usize) -> Result<(), String> {
        self.table.join_cell(ring, name)
    }

    /// Those of the cells `ids` that are open, without volume, turned
    /// inside out or tangled as joined now.
    pub fn failing(&self, points: &[Vec3], cells: &[Cell], ids: &[usize]) -> Vec<usize> {
        (ids.iter().copied())
            .filter(|&id| {
                verify::exported_cell(points, &self.table, cells, id)
                    .0
                    .bad()
            })
            .collect()
    }
}

/// How the column of a start vertex is cut into sectors.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Cutting {
    /// Into the fewest sectors that will do.
    Fewest,
    /// Into sectors of at most this many halves of corners.
    Most(usize),
}

/// The block of [`build`] with the columns of the start vertices `cut`
/// cut into sectors, and the start vertex of every cell.
fn build_columns(
    surface: &[Vec3],
    solid: &SweptSolid,
    corners: &Corners,
    cut: &HashMap<usize, Cutting>,
) -> Result<(Block, Vec<usize>), String> {
    let n = solid.layers;
    if n == 0 || solid.start.is_empty() || solid.far_patch.len() != solid.start.len() {
        return Err(
            "a swept solid needs layers, start triangles and a patch for each far triangle".into(),
        );
    }
    // the start end: triangles round every vertex, rim edges
    let mut round: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    let mut uses: HashMap<[usize; 2], usize> = HashMap::new();
    for (ti, (t, _)) in solid.start.iter().enumerate() {
        for j in 0..3 {
            round.entry(t[j]).or_default().push((ti, j));
            *uses.entry(sorted2(t[j], t[(j + 1) % 3])).or_default() += 1;
        }
    }
    if uses.values().any(|&c| c > 2) {
        return Err("an edge of the start end has more than two triangles".into());
    }
    for &v in round.keys() {
        let ok = (solid.columns.get(&v)).is_some_and(|c| {
            (c.len() == 2 || c.len() == n + 1) && c.iter().all(|&x| x < surface.len())
        });
        if !ok {
            return Err(format!(
                "start vertex {v} has no column of 2 or {} points",
                n + 1
            ));
        }
    }
    let rim: HashMap<[usize; 2], ()> = (uses.iter())
        .filter(|&(_, &c)| c == 1)
        .map(|(&e, _)| (e, ()))
        .collect();
    let mut strip: HashMap<([usize; 2], usize), &StripQuad> = HashMap::new();
    for q in &solid.strips {
        strip.insert((sorted2(q.edge[0], q.edge[1]), q.layer), q);
    }
    for e in rim.keys() {
        if e.iter().any(|v| solid.columns[v].len() != n + 1) {
            return Err(format!("rim vertex of edge {e:?} has no point per row"));
        }
        if (0..n).any(|k| !strip.contains_key(&(*e, k))) {
            return Err(format!("rim edge {e:?} has no strip over all layers"));
        }
    }
    let mut b = Builder {
        surface,
        solid,
        corners,
        rim,
        ids: HashMap::new(),
        points: Vec::new(),
        keys: Vec::new(),
    };
    let mut cells: Vec<Cell> = Vec::new();
    let mut boundary: Vec<BoundaryFace> = Vec::new();
    let mut total = 0.0;
    let mut start_of: Vec<usize> = Vec::new();
    let (mut columns_cut, mut cells_from_cuts) = (0, 0);
    for (&v, corners_of) in &round {
        let on_rim = corners_of.iter().any(|&(ti, j)| {
            let t = solid.start[ti].0;
            b.rim.contains_key(&sorted2(v, t[(j + 1) % 3]))
                || b.rim.contains_key(&sorted2(v, t[(j + 2) % 3]))
        });
        // one column of cells over the whole dual polygon of the point;
        // where the solver's fan of that polygon folds over on a curved
        // row (see `sectors`), a column over each of its sectors
        let whole = Sector {
            corners: corners_of
                .iter()
                .map(|&(ti, j)| (ti, j, [true; 2]))
                .collect(),
            cuts: [None; 2],
        };
        let (cells_before, boundary_before, total_before) = (cells.len(), boundary.len(), total);
        let mut columns = vec![whole];
        let mut split = false;
        'column: loop {
            for sector in &columns {
                for k in 0..n {
                    let owner = cells.len();
                    let (v0, v1) = (b.vertex(v, k), b.vertex(v, k + 1));
                    let mut faces: Vec<Vec<usize>> = Vec::new();
                    let mut volume = 0.0;
                    let mut inward = Vec3::ZERO;
                    for &(ti, j, halves) in &sector.corners {
                        let (t, patch) = solid.start[ti];
                        let (x, y) = (t[(j + 1) % 3], t[(j + 2) % 3]);
                        let (c0, c1) = (b.centre(ti, k), b.centre(ti, k + 1));
                        if c0 == usize::MAX || c1 == usize::MAX {
                            return Err(
                                "a start triangle has a vertex without its far point".into()
                            );
                        }
                        let (mx0, mx1) = (b.middle(v, x, k), b.middle(v, x, k + 1));
                        let (my0, my1) = (b.middle(v, y, k), b.middle(v, y, k + 1));
                        inward =
                            inward + (b.points[c0] - b.points[v0]) + (b.points[c1] - b.points[v1]);
                        // the two small triangles at this corner, row k and k + 1
                        for ((low, high), _) in [
                            ([v0, mx0, c0], [v1, mx1, c1]),
                            ([v0, c0, my0], [v1, c1, my1]),
                        ]
                        .into_iter()
                        .zip(halves)
                        .filter(|h| h.1)
                        {
                            let vol = wedge_volume(&b.points, low, high);
                            if vol <= 0.0 {
                                return Err(format!(
                                    "a prism of the sweep has no volume at start vertex {v}, layer {k}"
                                ));
                            }
                            volume += vol;
                            // ends: out of the cell
                            faces.push(low.to_vec());
                            faces.push(vec![high[0], high[2], high[1]]);
                            if k == 0 {
                                boundary.push(BoundaryFace {
                                    nodes: low.to_vec(),
                                    patch,
                                    owner,
                                });
                            }
                            if k + 1 == n {
                                boundary.push(BoundaryFace {
                                    nodes: vec![high[0], high[2], high[1]],
                                    patch: solid.far_patch[ti],
                                    owner,
                                });
                            }
                        }
                        // towards the cells of x and y; on a rim edge along the
                        // line that parts the strip
                        for ((other, m0, m1, forward), _) in
                            [(x, mx0, mx1, true), (y, my0, my1, false)]
                                .into_iter()
                                .zip(halves)
                                .filter(|h| h.1)
                        {
                            let e = sorted2(v, other);
                            let mut path: Vec<usize> = Vec::new();
                            if b.rim.contains_key(&e) {
                                let q = strip[&(e, k)];
                                let row = [b.on_surface(e[0], k), b.on_surface(e[1], k)];
                                let has = |t: &[usize; 3], v: Option<usize>| {
                                    v.is_some_and(|v| t.contains(&v))
                                };
                                let low = (q.triangles.iter())
                            .position(|t| has(t, row[0]) && has(t, row[1]))
                            .ok_or_else(|| format!("the strip of rim edge {e:?} at layer {k} has no triangle on its lower edge"))?;
                                let (lower, upper) = (q.triangles[low], q.triangles[1 - low]);
                                let shared: Vec<usize> = lower
                                    .iter()
                                    .copied()
                                    .filter(|v| upper.contains(v))
                                    .collect();
                                let [d0, d1] = shared[..] else {
                                    return Err(format!(
                                        "the strip of rim edge {e:?} at layer {k} is no quadrilateral"
                                    ));
                                };
                                let (kl, ku, kd) =
                                    (sorted3(lower), sorted3(upper), sorted2(d0, d1));
                                path.push(b.node(Key::Face(kl), |s| s.face_at(kl)));
                                path.push(b.node(Key::Edge(kd), |s| s.edge_at(kd)));
                                path.push(b.node(Key::Face(ku), |s| s.face_at(ku)));
                                // the small triangles of the strip at this cell's
                                // two corners
                                let mine = [b.on_surface(v, k), b.on_surface(v, k + 1)];
                                for t in q.triangles {
                                    for (corner, nodes) in b.small(t) {
                                        if mine.contains(&Some(corner)) {
                                            faces.push(nodes.to_vec());
                                            boundary.push(BoundaryFace {
                                                nodes: nodes.to_vec(),
                                                patch: q.patch,
                                                owner,
                                            });
                                        }
                                    }
                                }
                            }
                            // (c, m) at row k, up the edge middles, back down the
                            // centres; wound as the wedge's side
                            let mut face = if forward {
                                let mut f = vec![c0, m0];
                                f.extend(path.iter().copied());
                                f.extend([m1, c1]);
                                f
                            } else {
                                let mut f = vec![m0, c0, c1, m1];
                                f.extend(path.iter().rev().copied());
                                f
                            };
                            face.dedup();
                            faces.push(face);
                        }
                    }
                    total += volume;
                    let axis = (b.points[v0] + b.points[v1]) * 0.5;
                    if split {
                        // the faces towards the sectors beside this one, and a
                        // point all of the sector is seen from: between the
                        // point's upright edge and the sector's far corners
                        let mut seen = (b.points[v0] + b.points[v1]) * 2.0;
                        let mut count = 4.0;
                        for f in &faces {
                            for &i in f {
                                seen = seen + b.points[i];
                                count += 1.0;
                            }
                        }
                        for (side, cut) in sector.cuts.iter().enumerate() {
                            let Some(cut) = cut else { continue };
                            let (c0, c1) = (b.cut_node(v, *cut, k), b.cut_node(v, *cut, k + 1));
                            // on the rim the strips cut the upright edge in two
                            let mut face = if side == 0 {
                                vec![c0, v0, v1, c1]
                            } else {
                                vec![v0, c0, c1, v1]
                            };
                            if let (true, Some(x), Some(y)) =
                                (on_rim, b.on_surface(v, k), b.on_surface(v, k + 1))
                            {
                                let e = sorted2(x, y);
                                let middle = b.node(Key::Edge(e), |s| s.edge_at(e));
                                face.insert(if side == 0 { 2 } else { 4 }, middle);
                            }
                            faces.push(face);
                        }
                        cells.push(Cell {
                            element: Element::Polyhedron(Box::new(Polyhedron::new(
                                faces,
                                seen / count,
                                None,
                                volume,
                            ))),
                            layer: 0,
                            region: 0,
                        });
                        continue;
                    }
                    if !on_rim {
                        // the dual polygon of an inner point is seen whole from
                        // the point itself
                        cells.push(Cell {
                            element: Element::Polyhedron(Box::new(Polyhedron::new(
                                faces, axis, None, volume,
                            ))),
                            layer: 0,
                            region: 0,
                        });
                        continue;
                    }
                    // a strict kernel point: beside the upright edge of the rim
                    // point, towards the inside of both strips at it
                    let reach = (faces.iter().flatten())
                        .map(|&i| (b.points[i] - axis).length())
                        .filter(|&l| l > 0.0)
                        .fold(f64::INFINITY, f64::min);
                    let mut inside = inward / (2 * corners_of.len()) as f64;
                    let mut sides: Vec<Vec3> = Vec::new();
                    for &(ti, j) in corners_of {
                        let t = solid.start[ti].0;
                        for other in [t[(j + 1) % 3], t[(j + 2) % 3]] {
                            if b.rim.contains_key(&sorted2(v, other)) {
                                let to = b.vertex(other, k);
                                let d = b.points[to] - b.points[v0];
                                if d.length() > 0.0 {
                                    sides.push(d / d.length());
                                }
                            }
                        }
                    }
                    if let [d, e] = sides[..] {
                        // the bisector of the two rim edges, on the solid's side
                        let up = b.points[v1] - b.points[v0];
                        let mut bisector = d + e;
                        if bisector.length() < 1e-6 {
                            bisector = up.cross(d);
                        }
                        if bisector.dot(inside) < 0.0 {
                            bisector = bisector * -1.0;
                        }
                        inside = bisector;
                    }
                    let length = inside.length();
                    if length.is_nan() || length <= 0.0 || !reach.is_finite() {
                        return Err(format!("no inside direction at rim vertex {v}"));
                    }
                    let witness = axis + inside * (0.05 * reach / length);
                    cells.push(Cell {
                        element: Element::Polyhedron(Box::new(Polyhedron::new(
                            faces, witness, None, volume,
                        ))),
                        layer: 0,
                        region: 0,
                    });
                }
            }
            if split {
                break 'column;
            }
            // cut: a column that fails in the block (see `build`), and a
            // curved one whose cells fail on their own, their faces not
            // yet joined to those of their neighbours
            let alone = !verify::failing_cells(&b.points, &cells[cells_before..])
                .unwrap_or_default()
                .is_empty();
            let cutting = cut.get(&v);
            let most = match cutting {
                Some(Cutting::Most(m)) => Some(*m),
                _ => None,
            };
            match sectors(
                &mut b,
                v,
                corners_of,
                on_rim,
                cutting.is_some(),
                most,
                alone,
            ) {
                Some(parts) => {
                    cells.truncate(cells_before);
                    boundary.truncate(boundary_before);
                    total = total_before;
                    columns = parts;
                    split = true;
                }
                None => break 'column,
            }
        }
        start_of.resize(cells.len(), v);
        if split {
            columns_cut += 1;
            cells_from_cuts += cells.len() - cells_before - n;
        }
    }
    let pieces: Vec<Option<Piece>> = boundary.iter().map(|f| b.piece(&f.nodes)).collect();
    let across = (pieces.iter())
        .map(|piece| corners.across.get(piece.as_ref()?).copied())
        .collect();
    Ok((
        Block {
            points: b.points,
            cells,
            boundary,
            pieces,
            across,
            volume: total,
            columns_cut,
            cells_from_cuts,
        },
        start_of,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plate 4 x 4 x 0.3 with a square hole: the start end at z = 0 is a
    /// grid of 15 squares cut into triangles (five of its points lie on
    /// no rim), the far end its
    /// copy at z = 0.3, the outer rim and the hole's wall strips of
    /// `layers` quadrilaterals with the diagonal one way on even layers
    /// and the other way on odd ones.
    fn plate(layers: usize) -> (Vec<Vec3>, SweptSolid) {
        let t = 0.3;
        let mut points: Vec<Vec3> = Vec::new();
        let mut columns: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let at = |i: usize, j: usize| 5 * j + i;
        for j in 0..5 {
            for i in 0..5 {
                points.push(Vec3::new(i as f64, j as f64, 0.0));
            }
        }
        let on_rim = |v: usize| {
            let (i, j) = (v % 5, v / 5);
            i == 0 || j == 0 || i == 4 || j == 4 || ((1..=2).contains(&i) && (1..=2).contains(&j))
        };
        for v in 0..25 {
            let mut column = vec![v];
            let rows: Vec<usize> = if on_rim(v) {
                (1..=layers).collect()
            } else {
                vec![layers]
            };
            for k in rows {
                column.push(points.len());
                points.push(points[v] + Vec3::new(0.0, 0.0, t * k as f64 / layers as f64));
            }
            columns.insert(v, column);
        }
        let mut start = Vec::new();
        for j in 0..4 {
            for i in 0..4 {
                if (i, j) == (1, 1) {
                    continue;
                }
                let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                // out of the solid: down
                start.push(([a, c, b], 3));
                start.push(([a, d, c], 3));
            }
        }
        let mut uses: HashMap<[usize; 2], usize> = HashMap::new();
        for (t, _) in &start {
            for j in 0..3 {
                *uses.entry(sorted2(t[j], t[(j + 1) % 3])).or_default() += 1;
            }
        }
        let mut strips = Vec::new();
        for (t, _) in &start {
            for j in 0..3 {
                let (a, b) = (t[j], t[(j + 1) % 3]);
                if uses[&sorted2(a, b)] != 1 {
                    continue;
                }
                for k in 0..layers {
                    let (a0, b0) = (columns[&a][k], columns[&b][k]);
                    let (a1, b1) = (columns[&a][k + 1], columns[&b][k + 1]);
                    // the start triangle runs a -> b, the strip b -> a
                    let triangles = if k % 2 == 0 {
                        [[b0, a0, a1], [b0, a1, b1]]
                    } else {
                        [[b0, a0, b1], [a0, a1, b1]]
                    };
                    strips.push(StripQuad {
                        edge: [a, b],
                        layer: k,
                        triangles,
                        patch: 5,
                    });
                }
            }
        }
        let far_patch = vec![4; start.len()];
        (
            points,
            SweptSolid {
                start,
                far_patch,
                columns,
                layers,
                strips,
            },
        )
    }

    /// The centres of the strip triangles, on the middle line of their
    /// quadrilateral at the height of their centroid.
    fn on_middle_lines(points: &[Vec3], solid: &SweptSolid) -> Corners {
        let mut corners = Corners::default();
        for q in &solid.strips {
            let (a, b) = (&solid.columns[&q.edge[0]], &solid.columns[&q.edge[1]]);
            let low = (points[a[q.layer]] + points[b[q.layer]]) * 0.5;
            let high = (points[a[q.layer + 1]] + points[b[q.layer + 1]]) * 0.5;
            for t in q.triangles {
                let c = (points[t[0]] + points[t[1]] + points[t[2]]) / 3.0;
                let s = (c - low).dot(high - low) / (high - low).dot(high - low);
                corners.faces.insert(sorted3(t), low + (high - low) * s);
            }
        }
        corners
    }

    /// Invariant (MD-24): the cells of a swept solid close (every inner
    /// face is used by two cells in opposite order), fill the solid, pass
    /// the solver rules, and show on the solid's surface exactly the six
    /// small triangles a neighbour makes of every surface triangle.
    /// Breaks when a rim cell forgets the strip's small triangles or the
    /// line between two rim cells takes the wrong diagonal (unpaired
    /// faces), when the kernel point of a cell at the reentrant corner of
    /// the hole lies outside it (solver rules), or when a row between the
    /// ends is not the interpolation (volume). No other test builds the
    /// cells without the engine.
    #[test]
    fn the_prisms_of_a_plate_with_a_hole_close_and_fill_it() {
        for layers in [1, 3] {
            let (points, solid) = plate(layers);
            let corners = on_middle_lines(&points, &solid);
            let block = build(&points, &solid, &corners, &mut |_| Vec::new()).unwrap();
            assert_eq!(block.cells.len(), 25 * layers);
            let check = block.check(5).unwrap();
            assert_eq!(check.solver_rules.failing_cells, 0);
            assert!(
                (block.volume - 15.0 * 0.3).abs() < 1e-12,
                "{}",
                block.volume
            );
            // start, far, sides (outer rim 16 and hole 4 unit edges)
            assert!((check.areas[2] - 15.0).abs() < 1e-12, "{:?}", check.areas);
            assert!((check.areas[3] - 15.0).abs() < 1e-12, "{:?}", check.areas);
            assert!(
                (check.areas[4] - 20.0 * 0.3).abs() < 1e-12,
                "{:?}",
                check.areas
            );
            // six small triangles per surface triangle
            let surface_triangles = 2 * solid.start.len() + 2 * solid.strips.len();
            assert_eq!(block.boundary.len(), 6 * surface_triangles);
            assert!(block.boundary.iter().all(|f| f.nodes.len() == 3));
        }
    }

    /// A tube wall: the start end is the outside cylinder (radius 1, 16
    /// points round, 4 rows along the axis), the far end the bore (radius
    /// 0.8), the two flat ends are the strips.
    fn tube(layers: usize) -> (Vec<Vec3>, SweptSolid) {
        let angles: Vec<f64> = (0..16)
            .map(|i| std::f64::consts::TAU * i as f64 / 16.0)
            .collect();
        tube_of(layers, &angles, &[0.0, 0.4, 0.8, 1.2])
    }

    /// The tube wall of [`tube`] with its points at the angles `angles`
    /// round the axis and the heights `heights` along it.
    fn tube_of(layers: usize, angles: &[f64], heights: &[f64]) -> (Vec<Vec3>, SweptSolid) {
        let (n, rows, bore) = (angles.len(), heights.len(), 0.8);
        let at = |i: usize, j: usize| n * j + i % n;
        let mut points: Vec<Vec3> = Vec::new();
        for &z in heights {
            for &angle in angles {
                points.push(Vec3::new(angle.cos(), angle.sin(), z));
            }
        }
        let mut columns: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for v in 0..n * rows {
            let on_rim = v / n == 0 || v / n == rows - 1;
            let mut column = vec![v];
            let rows_up: Vec<usize> = if on_rim {
                (1..=layers).collect()
            } else {
                vec![layers]
            };
            for k in rows_up {
                let inwards = 1.0 - (1.0 - bore) * k as f64 / layers as f64;
                column.push(points.len());
                points.push(Vec3::new(
                    points[v].x * inwards,
                    points[v].y * inwards,
                    points[v].z,
                ));
            }
            columns.insert(v, column);
        }
        let mut start = Vec::new();
        for j in 0..rows - 1 {
            for i in 0..n {
                let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                // out of the solid: away from the axis
                start.push(([a, b, c], 3));
                start.push(([a, c, d], 3));
            }
        }
        let mut uses: HashMap<[usize; 2], usize> = HashMap::new();
        for (t, _) in &start {
            for j in 0..3 {
                *uses.entry(sorted2(t[j], t[(j + 1) % 3])).or_default() += 1;
            }
        }
        let mut strips = Vec::new();
        for (t, _) in &start {
            for j in 0..3 {
                let (a, b) = (t[j], t[(j + 1) % 3]);
                if uses[&sorted2(a, b)] != 1 {
                    continue;
                }
                for k in 0..layers {
                    let (a0, b0) = (columns[&a][k], columns[&b][k]);
                    let (a1, b1) = (columns[&a][k + 1], columns[&b][k + 1]);
                    strips.push(StripQuad {
                        edge: [a, b],
                        layer: k,
                        triangles: [[b0, a0, a1], [b0, a1, b1]],
                        patch: 5,
                    });
                }
            }
        }
        let far_patch = vec![4; start.len()];
        (
            points,
            SweptSolid {
                start,
                far_patch,
                columns,
                layers,
                strips,
            },
        )
    }

    /// Invariant (MD-24): the prisms of a tube wall, whose far end is
    /// smaller than its start end and whose ends are curved, close, pass
    /// the solver rules and fill the wall between its two triangulated
    /// cylinders. Breaks when the builder takes the far end for a shifted
    /// copy of the start end (a plate): the rows between would not lie on
    /// the lines from a point to its image, and the faces on the bore
    /// would not be the six small triangles of the bore's own triangles.
    /// The plate tests cannot see it: there the two ends are alike.
    #[test]
    fn the_prisms_of_a_tube_wall_close_and_fill_it() {
        let (points, solid) = tube(3);
        let corners = on_middle_lines(&points, &solid);
        let block = build(&points, &solid, &corners, &mut |_| Vec::new()).unwrap();
        assert_eq!(block.cells.len(), 16 * 4 * 3);
        let check = block.check(5).unwrap();
        assert_eq!(check.solver_rules.failing_cells, 0);
        // the wall between two prisms of 16 sides, 1.2 long
        let ring = 8.0 * (std::f64::consts::TAU / 16.0).sin();
        let wall = ring * (1.0 - 0.8 * 0.8) * 1.2;
        assert!(
            (block.volume / wall - 1.0).abs() < 0.01,
            "{} against {wall}",
            block.volume
        );
        // the two flat ends: rings of 16 trapezoids
        assert!(
            (check.areas[4] / (2.0 * ring * (1.0 - 0.8 * 0.8)) - 1.0).abs() < 1e-9,
            "{:?}",
            check.areas
        );
        // the bore is smaller than the outside by the ratio of the radii
        assert!(
            (check.areas[3] / check.areas[2] - 0.8).abs() < 0.01,
            "{:?}",
            check.areas
        );
        let surface_triangles = 2 * solid.start.len() + 2 * solid.strips.len();
        assert_eq!(block.boundary.len(), 6 * surface_triangles);
        assert!(
            check.inner_non_orthogonality < 45.0,
            "{}",
            check.inner_non_orthogonality
        );
    }

    /// Invariant: the corners of the cell faces on the surface are where
    /// [`Corners`] puts them, so a neighbour that moved a corner onto the
    /// exact wall finds the same point. Breaks when the builder takes the
    /// plain middle of an edge although a move is given.
    #[test]
    fn a_moved_corner_is_taken_as_given() {
        let (points, solid) = plate(2);
        let mut corners = on_middle_lines(&points, &solid);
        let (t, _) = solid.start[0];
        let e = sorted2(t[0], t[1]);
        let moved = (points[e[0]] + points[e[1]]) * 0.5 + Vec3::new(0.0, 0.0, -0.01);
        corners.edges.insert(e, moved);
        let block = build(&points, &solid, &corners, &mut |_| Vec::new()).unwrap();
        assert!(block.points.contains(&moved));
        let plain = (points[e[0]] + points[e[1]]) * 0.5;
        assert!(!block.points.contains(&plain));
    }

    /// Invariant: a surface that is no sweep is refused with the place,
    /// not built into open cells. Breaks when a missing strip is skipped.
    #[test]
    fn a_rim_edge_without_its_strip_is_refused() {
        let (points, mut solid) = plate(2);
        solid.strips.pop();
        let why = build(&points, &solid, &Corners::default(), &mut |_| Vec::new())
            .err()
            .unwrap();
        assert!(why.contains("no strip over all layers"), "{why}");
    }

    /// Invariant (MD-24): the angle at a face between two cells of a
    /// block is taken with all the rings the two cells share as one face,
    /// as the solver file has it (the hand-off joins them). Two cells one
    /// above the other, parted by a roof of two slopes at 75 degrees: each
    /// slope alone stands at 75 degrees to the line between the cells,
    /// the roof as one face is square to it. Breaks when every ring is
    /// judged alone: the report then counted 98 faces above 70 degrees in
    /// the swept tubes of the heat exchanger where FoehnCraft, reading
    /// the file, found fewer, and 12 in a tube sheet where it found none.
    /// The other tests of the block have cells that share one ring.
    #[test]
    fn two_rings_between_two_cells_are_judged_as_the_one_face_they_become() {
        let rise = 75f64.to_radians().tan();
        let v = Vec3::new;
        let points = vec![
            // bottom
            v(0.0, 0.0, 0.0),
            v(0.0, 1.0, 0.0),
            v(2.0, 0.0, 0.0),
            v(2.0, 1.0, 0.0),
            // eaves
            v(0.0, 0.0, 1.0),
            v(0.0, 1.0, 1.0),
            v(2.0, 0.0, 1.0),
            v(2.0, 1.0, 1.0),
            // ridge
            v(1.0, 0.0, 1.0 + rise),
            v(1.0, 1.0, 1.0 + rise),
            // top
            v(0.0, 0.0, 10.0),
            v(0.0, 1.0, 10.0),
            v(2.0, 0.0, 10.0),
            v(2.0, 1.0, 10.0),
        ];
        let lower = vec![
            vec![0, 1, 3, 2],
            vec![0, 4, 5, 1],
            vec![2, 3, 7, 6],
            vec![0, 2, 6, 8, 4],
            vec![1, 5, 9, 7, 3],
            vec![4, 8, 9, 5],
            vec![8, 6, 7, 9],
        ];
        let upper = vec![
            vec![5, 9, 8, 4],
            vec![9, 7, 6, 8],
            vec![10, 12, 13, 11],
            vec![4, 10, 11, 5],
            vec![6, 7, 13, 12],
            vec![4, 8, 6, 12, 10],
            vec![5, 11, 13, 7, 9],
        ];
        let cell = |faces: Vec<Vec<usize>>, inside: Vec3, volume: f64| Cell {
            element: Element::Polyhedron(Box::new(Polyhedron::new(faces, inside, None, volume))),
            layer: 0,
            region: 0,
        };
        let block = Block {
            points,
            cells: vec![
                cell(lower, v(1.0, 0.5, 0.5), 2.0 + rise),
                cell(upper, v(1.0, 0.5, 8.0), 18.0 - rise),
            ],
            boundary: Vec::new(),
            pieces: Vec::new(),
            across: Vec::new(),
            volume: 20.0,
            columns_cut: 0,
            cells_from_cuts: 0,
        };
        let (worst, steep) = block.inner_non_orthogonality();
        assert!(worst < 1e-9, "{worst}");
        assert_eq!(steep, 0);
    }

    /// Invariant (MD-24): the cells of a swept solid are judged as the
    /// hand-off writes them, with the small triangles a cell shares with
    /// one cell across joined into one polygon, and a column whose cell
    /// fails so is cut into sectors until it passes. Here one point of a
    /// tube wall has a neighbour cell on three of the six triangles round
    /// it and another on the rest, and the corners of its faces lie far
    /// off the middle (two edge middles and one triangle centre far out,
    /// the others near the point), as an uneven surface mesh leaves
    /// them: every cell passes on its small triangles, but the polygon
    /// of the three triangles, fanned from its mean, folds over on the
    /// curved wall and tangles the cell. Breaks when the block is judged
    /// with its boundary pieces apart (the first heat exchanger with
    /// swept tubes and a finer wall was refused at the hand-off for one
    /// such cell among 408,971), or when the failing column is not cut.
    /// The other tests give no cell across, so nothing is joined there.
    #[test]
    fn a_face_joined_per_cell_across_that_folds_cuts_its_column() {
        let (points, solid) = tube(3);
        let v = 16 + 3;
        // the corners of start triangles at v, in their order round it
        let mut at: Vec<(usize, usize)> = Vec::new();
        let first = (solid.start.iter())
            .position(|(t, _)| t.contains(&v))
            .unwrap();
        let mut ti = first;
        loop {
            let t = solid.start[ti].0;
            let j = t.iter().position(|&x| x == v).unwrap();
            at.push((ti, j));
            let y = t[(j + 2) % 3];
            ti = (solid.start.iter())
                .position(|(u, _)| {
                    let k = u.iter().position(|&x| x == v);
                    k.is_some_and(|k| u[(k + 1) % 3] == y)
                })
                .unwrap();
            if ti == first {
                break;
            }
        }
        assert_eq!(at.len(), 6);
        let (begin, len) = (2, 3);
        let mut corners = on_middle_lines(&points, &solid);
        let x_of = |k: usize| {
            let (ti, j) = at[(begin + k) % 6];
            solid.start[ti].0[(j + 1) % 3]
        };
        for (k, share) in [(0, 0.8), (1, 0.8), (len - 1, 0.2), (len, 0.2)] {
            let x = x_of(k);
            let middle = points[v] + (points[x] - points[v]) * share;
            corners.edges.insert(sorted2(v, x), middle);
        }
        for k in 0..len {
            let t = solid.start[at[(begin + k) % 6].0].0;
            let c = (points[t[0]] + points[t[1]] + points[t[2]]) / 3.0;
            // from the point through the centroid: 1.5 is the far edge
            let share = if k == 0 { 1.05 } else { 0.3 };
            let centre = points[v] + (c - points[v]) * share;
            corners.faces.insert(sorted3(t), centre);
        }
        let apart = corners.clone();
        for (k, &(ti, j)) in at.iter().enumerate() {
            let t = solid.start[ti].0;
            let inside = (k + 6 - begin) % 6 < len;
            for x in [t[(j + 1) % 3], t[(j + 2) % 3]] {
                corners
                    .across
                    .insert((sorted3(t), v, x), usize::from(inside));
            }
        }
        // with its pieces apart every cell passes and no column is cut
        let whole = build(&points, &solid, &apart, &mut |_| Vec::new()).unwrap();
        assert_eq!(whole.columns_cut, 0);
        assert!(whole.check(5).is_ok());
        // joined per cell across, the first cell over the point tangles
        let (uncut, start_of) = build_columns(&points, &solid, &corners, &HashMap::new()).unwrap();
        let failing = verify::failing_cells_joined(
            &uncut.points,
            &uncut.cells,
            &uncut.boundary,
            &uncut.across,
        )
        .unwrap();
        assert_eq!(failing.len(), 1, "{failing:?}");
        assert_eq!(start_of[failing[0]], v);
        let why = uncut.check(5).err().unwrap_or_default();
        assert!(why.contains("tangled 1"), "{why}");
        // so its column is cut, and the block passes as it will be written
        let block = build(&points, &solid, &corners, &mut |_| Vec::new()).unwrap();
        assert_eq!(block.columns_cut, 1);
        assert!(block.cells_from_cuts > 0);
        let check = block.check(5).unwrap();
        assert_eq!(check.solver_rules.failing_cells, 0);
        assert!((block.volume - whole.volume).abs() < 1e-12 * whole.volume);
        // a cell of a neighbour that fails across cells of the block has
        // their columns cut too, down to one prism per small triangle
        let mut asked = 0;
        let block = build(&points, &solid, &apart, &mut |block| {
            asked += 1;
            (0..block.cells.len().min(3)).collect()
        })
        .unwrap();
        assert_eq!(asked, 4);
        assert_eq!(block.columns_cut, 1);
        // the first column stands on the rim: three corners of two
        // halves each, three cells across
        assert_eq!(block.cells_from_cuts, (6 - 1) * 3);
        assert!(block.check(5).is_ok());
    }
}
