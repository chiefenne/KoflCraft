//! A housing's surface as a body one can ask questions of (PS-28): how
//! far a point is from it, on which side the point lies, and where its
//! flat openings are.
//!
//! Distances come from a bounding-volume tree over the triangles
//! (Ericson, "Real-Time Collision Detection", 2005, 5.1.5 for the closest
//! point on a triangle). The side comes from the generalized winding
//! number (Jacobson, Kavan and Sorkine-Hornung, "Robust inside-outside
//! segmentation using generalized winding numbers", SIGGRAPH 2013), summed
//! over the same tree with a far cluster replaced by its dipole (Barill,
//! Dickson, Schmidt, Levin and Jacobson, "Fast winding numbers for soups
//! and clouds", SIGGRAPH 2018), so a surface with small cracks still has
//! an inside.

use std::collections::HashMap;

pub type Point = [f64; 3];

pub(crate) fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn length(a: Point) -> f64 {
    dot(a, a).sqrt()
}

pub(crate) fn along(p: Point, d: Point, t: f64) -> Point {
    [p[0] + t * d[0], p[1] + t * d[1], p[2] + t * d[2]]
}

pub(crate) fn unit(a: Point) -> Option<Point> {
    let n = length(a);
    (n > 1e-300 && n.is_finite()).then(|| a.map(|x| x / n))
}

/// Triangles in a leaf of the tree.
const LEAF: usize = 4;
/// A cluster this many radii away counts as its dipole.
const FAR: f64 = 2.5;

#[derive(Clone, Debug)]
struct Node {
    lo: Point,
    hi: Point,
    /// Leaf: first index and count into `order`; inner: the two children.
    a: u32,
    b: u32,
    leaf: bool,
    /// The cluster's dipole: area-weighted normal, centre and radius.
    normal: Point,
    centre: Point,
    radius: f64,
}

/// A tree over some triangles of a body.
#[derive(Clone, Debug)]
pub(crate) struct Tree {
    nodes: Vec<Node>,
    triangles: Vec<[Point; 3]>,
}

impl Tree {
    pub(crate) fn new(mut triangles: Vec<[Point; 3]>) -> Self {
        let mut nodes = Vec::with_capacity(triangles.len() / 2 + 1);
        if !triangles.is_empty() {
            let n = triangles.len();
            Self::build(&mut triangles, 0, n, &mut nodes);
        }
        Self { nodes, triangles }
    }

    fn build(t: &mut [[Point; 3]], first: usize, count: usize, nodes: &mut Vec<Node>) -> u32 {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let (mut normal, mut centre, mut area) = ([0.0; 3], [0.0; 3], 0.0);
        let own = &mut t[first..first + count];
        for tri in own.iter() {
            for p in tri {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
            let n = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0])).map(|x| 0.5 * x);
            let a = length(n);
            for k in 0..3 {
                normal[k] += n[k];
                centre[k] += a * (tri[0][k] + tri[1][k] + tri[2][k]) / 3.0;
            }
            area += a;
        }
        let centre = if area > 0.0 {
            centre.map(|x| x / area)
        } else {
            [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]))
        };
        let radius = own
            .iter()
            .flatten()
            .map(|p| length(sub(*p, centre)))
            .fold(0.0, f64::max);
        let id = nodes.len();
        nodes.push(Node {
            lo,
            hi,
            a: first as u32,
            b: count as u32,
            leaf: count <= LEAF,
            normal,
            centre,
            radius,
        });
        if count > LEAF {
            let axis = (0..3)
                .max_by(|&i, &j| (hi[i] - lo[i]).total_cmp(&(hi[j] - lo[j])))
                .unwrap_or(0);
            let half = count / 2;
            let mid = |t: &[Point; 3]| t[0][axis] + t[1][axis] + t[2][axis];
            own.select_nth_unstable_by(half, |s, t| mid(s).total_cmp(&mid(t)));
            let a = Self::build(t, first, half, nodes);
            let b = Self::build(t, first + half, count - half, nodes);
            nodes[id].a = a;
            nodes[id].b = b;
        }
        id as u32
    }

    fn leaf(&self, n: &Node) -> &[[Point; 3]] {
        &self.triangles[n.a as usize..(n.a + n.b) as usize]
    }

    /// The distance to the nearest triangle, at most `cap`; infinite
    /// without triangles (and `cap` infinite).
    pub(crate) fn distance(&self, p: Point, cap: f64) -> f64 {
        if self.nodes.is_empty() {
            return cap;
        }
        let far2 = |n: &Node| {
            let d = |k: usize| (n.lo[k] - p[k]).max(p[k] - n.hi[k]).max(0.0);
            let d = [d(0), d(1), d(2)];
            dot(d, d)
        };
        let mut best = cap * cap;
        let mut stack = [(0u32, 0.0f64); 64];
        stack[0] = (0, far2(&self.nodes[0]));
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let (id, d) = stack[top];
            if d >= best {
                continue;
            }
            let n = &self.nodes[id as usize];
            if n.leaf {
                for t in self.leaf(n) {
                    best = best.min(distance2(p, t));
                }
                continue;
            }
            let (da, db) = (
                far2(&self.nodes[n.a as usize]),
                far2(&self.nodes[n.b as usize]),
            );
            // The nearer child is looked at first.
            let (first, second) = if da <= db {
                ((n.a, da), (n.b, db))
            } else {
                ((n.b, db), (n.a, da))
            };
            stack[top] = second;
            stack[top + 1] = first;
            top += 2;
        }
        best.sqrt()
    }

    /// The generalized winding number at `p`: near 1 inside, near 0
    /// outside a surface whose normals point out.
    pub(crate) fn winding(&self, p: Point) -> f64 {
        if self.nodes.is_empty() {
            return 0.0;
        }
        let mut sum = 0.0;
        let mut stack = [0u32; 64];
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let n = &self.nodes[stack[top] as usize];
            let r = sub(n.centre, p);
            let d = length(r);
            if d > FAR * n.radius && d > 0.0 {
                sum += dot(r, n.normal) / (d * d * d);
            } else if n.leaf {
                for t in self.leaf(n) {
                    sum += solid_angle(p, t);
                }
            } else {
                stack[top] = n.a;
                stack[top + 1] = n.b;
                top += 2;
            }
        }
        sum / (4.0 * std::f64::consts::PI)
    }

    /// Whether the ray from `p` along `d` meets a triangle before `p + far
    /// d`.
    pub(crate) fn hit(&self, p: Point, d: Point, far: f64) -> bool {
        let mut stack = vec![0u32];
        if self.nodes.is_empty() {
            return false;
        }
        while let Some(id) = stack.pop() {
            let n = &self.nodes[id as usize];
            let (mut t0, mut t1) = (0.0f64, far);
            for k in 0..3 {
                if d[k].abs() < 1e-300 {
                    if p[k] < n.lo[k] || p[k] > n.hi[k] {
                        t1 = -1.0;
                    }
                } else {
                    let (a, b) = ((n.lo[k] - p[k]) / d[k], (n.hi[k] - p[k]) / d[k]);
                    t0 = t0.max(a.min(b));
                    t1 = t1.min(a.max(b));
                }
            }
            if t0 > t1 {
                continue;
            }
            if n.leaf {
                if self.leaf(n).iter().any(|t| crosses(p, d, t, far)) {
                    return true;
                }
            } else {
                stack.push(n.a);
                stack.push(n.b);
            }
        }
        false
    }
}

/// Möller and Trumbore's ray-triangle test.
fn crosses(p: Point, d: Point, t: &[Point; 3], far: f64) -> bool {
    let (e1, e2) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let h = cross(d, e2);
    let det = dot(e1, h);
    if det.abs() < 1e-300 {
        return false;
    }
    let s = sub(p, t[0]);
    let u = dot(s, h) / det;
    let q = cross(s, e1);
    let v = dot(d, q) / det;
    u >= 0.0 && v >= 0.0 && u + v <= 1.0 && {
        let at = dot(e2, q) / det;
        at > 0.0 && at < far
    }
}

/// The signed solid angle of a triangle seen from `p` (Van Oosterom and
/// Strackee, 1983).
fn solid_angle(p: Point, t: &[Point; 3]) -> f64 {
    let [a, b, c] = t.map(|v| sub(v, p));
    let (la, lb, lc) = (length(a), length(b), length(c));
    let num = dot(a, cross(b, c));
    let den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
    2.0 * num.atan2(den)
}

/// The squared distance from `p` to a triangle.
fn distance2(p: Point, t: &[Point; 3]) -> f64 {
    let [a, b, c] = *t;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    let to = |q: Point| {
        let r = sub(p, q);
        dot(r, r)
    };
    if d1 <= 0.0 && d2 <= 0.0 {
        return to(a);
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return to(b);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return to(along(a, ab, d1 / (d1 - d3)));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return to(c);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return to(along(a, ac, d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        return to(along(b, sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
    }
    let sum = va + vb + vc;
    if sum <= 0.0 || !sum.is_finite() {
        // A triangle without area: its edges were looked at above.
        return to(a).min(to(b)).min(to(c));
    }
    to(along(along(a, ab, vb / sum), ac, vc / sum))
}

/// A closed surface, its normals pointing out of it.
#[derive(Clone)]
pub struct Body {
    pub(crate) points: Vec<Point>,
    pub(crate) triangles: Vec<[u32; 3]>,
    pub(crate) tree: Tree,
    lo: Point,
    hi: Point,
    volume: f64,
    open_edges: usize,
}

impl std::fmt::Debug for Body {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Body")
            .field("triangles", &self.triangles.len())
            .field("volume", &self.volume)
            .finish()
    }
}

/// The flat faces of a body, with what finding them needed.
struct Flat {
    faces: Vec<Vec<usize>>,
    /// Each triangle's normal; `None` for one without area.
    normals: Vec<Option<Point>>,
    /// The triangles on each edge.
    by_edge: HashMap<(u32, u32), Vec<usize>>,
}

/// A flat opening of a housing: where its port may be.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct Opening {
    /// Its middle.
    pub at: Point,
    /// Out of the housing, of length 1.
    pub out: Point,
    /// From the middle to its farthest rim point.
    pub radius: f64,
    pub area: f64,
    /// Whether it is likely one of the housing's ports (not a bolt hole,
    /// not a side face).
    pub likely: bool,
}

impl Body {
    /// A body from triangles given by their corners times `scale`;
    /// corners with the same coordinates are one point. A surface whose
    /// normals point in is turned.
    pub fn new(soup: &[[Point; 3]], scale: f64) -> Result<Self, String> {
        if soup.is_empty() {
            return Err("the housing has no triangles".into());
        }
        if !(scale.is_finite() && scale > 0.0) {
            return Err("the housing's scale must be positive".into());
        }
        let mut ids: HashMap<[u64; 3], u32> = HashMap::with_capacity(soup.len());
        let mut points = Vec::new();
        let mut triangles = Vec::with_capacity(soup.len());
        for t in soup {
            if t.iter().flatten().any(|x| !x.is_finite()) {
                return Err("the housing has a corner that is not a finite number".into());
            }
            let v = t.map(|p| {
                *ids.entry(p.map(|x| (x + 0.0).to_bits()))
                    .or_insert_with(|| {
                        points.push(p.map(|x| x * scale));
                        points.len() as u32 - 1
                    })
            });
            if v[0] != v[1] && v[1] != v[2] && v[2] != v[0] {
                triangles.push(v);
            }
        }
        let corners = |t: &[u32; 3]| t.map(|v| points[v as usize]);
        let mut volume: f64 = triangles
            .iter()
            .map(|t| {
                let [a, b, c] = corners(t);
                dot(a, cross(b, c)) / 6.0
            })
            .sum();
        if volume < 0.0 {
            for t in &mut triangles {
                t.swap(1, 2);
            }
            volume = -volume;
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let size = length(sub(hi, lo));
        if volume <= 1e-12 * size * size * size {
            return Err("the housing encloses no volume: it must be a closed surface".into());
        }
        let mut edges: HashMap<(u32, u32), i32> = HashMap::with_capacity(2 * triangles.len());
        for t in &triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                *edges.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
            }
        }
        let open_edges = edges.values().filter(|&&n| n != 0).count();
        if 20 * open_edges > edges.len() {
            return Err(format!(
                "the housing is not a closed surface: {open_edges} of its {} edges have one side only",
                edges.len()
            ));
        }
        let tree = Tree::new(triangles.iter().map(corners).collect());
        Ok(Self {
            points,
            triangles,
            tree,
            lo,
            hi,
            volume,
            open_edges,
        })
    }

    pub fn bounds(&self) -> (Point, Point) {
        (self.lo, self.hi)
    }

    pub fn diagonal(&self) -> f64 {
        length(sub(self.hi, self.lo))
    }

    pub fn volume(&self) -> f64 {
        self.volume
    }

    pub fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    /// Edges without a neighbour (cracks): the inside is still found, but
    /// the surface should be healed.
    pub fn open_edges(&self) -> usize {
        self.open_edges
    }

    pub(crate) fn corners(&self, t: usize) -> [Point; 3] {
        self.triangles[t].map(|v| self.points[v as usize])
    }

    /// The distance to the surface.
    pub fn distance(&self, p: Point) -> f64 {
        self.tree.distance(p, f64::INFINITY)
    }

    /// Whether `p` lies inside the surface.
    pub fn inside(&self, p: Point) -> bool {
        (0..3).all(|k| p[k] >= self.lo[k] && p[k] <= self.hi[k]) && self.tree.winding(p) > 0.5
    }

    /// The flat faces: sets of triangles joined over edges in one plane.
    fn flat_faces(&self) -> Flat {
        let normals: Vec<Option<Point>> = (0..self.triangles.len())
            .map(|t| {
                let [a, b, c] = self.corners(t);
                unit(cross(sub(b, a), sub(c, a)))
            })
            .collect();
        let mut by_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        for (t, v) in self.triangles.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (v[i], v[(i + 1) % 3]);
                by_edge.entry((a.min(b), a.max(b))).or_default().push(t);
            }
        }
        let tol = 1e-5 * self.diagonal();
        let mut seen = vec![false; self.triangles.len()];
        let mut faces = Vec::new();
        for s in 0..self.triangles.len() {
            let Some(n) = normals[s].filter(|_| !seen[s]) else {
                continue;
            };
            let o = self.corners(s)[0];
            seen[s] = true;
            let mut face = vec![s];
            let mut next = 0;
            while next < face.len() {
                let v = self.triangles[face[next]];
                next += 1;
                for i in 0..3 {
                    let (a, b) = (v[i], v[(i + 1) % 3]);
                    for &t in by_edge.get(&(a.min(b), a.max(b))).into_iter().flatten() {
                        let flat = !seen[t]
                            && normals[t].is_none_or(|m| dot(m, n) > 0.999_99)
                            && self
                                .corners(t)
                                .iter()
                                .all(|p| dot(sub(*p, o), n).abs() < tol);
                        if flat {
                            seen[t] = true;
                            face.push(t);
                        }
                    }
                }
            }
            faces.push(face);
        }
        Flat {
            faces,
            normals,
            by_edge,
        }
    }

    /// How much of flat face `f`'s boundary, by length, turns by more than
    /// 30 degrees into the next face.
    fn sharp_share(&self, flat: &Flat, f: usize, n: Point) -> f64 {
        let own: std::collections::HashSet<usize> = flat.faces[f].iter().copied().collect();
        let (mut all, mut sharp) = (0.0, 0.0);
        for &t in &flat.faces[f] {
            let v = self.triangles[t];
            for i in 0..3 {
                let (a, b) = (v[i], v[(i + 1) % 3]);
                let beside = flat.by_edge.get(&(a.min(b), a.max(b)));
                let Some(other) = beside.and_then(|l| l.iter().find(|&&o| !own.contains(&o)))
                else {
                    continue;
                };
                let l = length(sub(self.points[a as usize], self.points[b as usize]));
                all += l;
                if flat.normals[*other].is_none_or(|m| dot(m, n) < 0.866) {
                    sharp += l;
                }
            }
        }
        if all > 0.0 { sharp / all } else { 0.0 }
    }

    /// The boundary loops of a flat face, as points in order.
    fn loops(&self, face: &[usize]) -> Vec<Vec<Point>> {
        let mut out: HashMap<(u32, u32), ()> = HashMap::new();
        for &t in face {
            let v = self.triangles[t];
            for i in 0..3 {
                let e = (v[i], v[(i + 1) % 3]);
                if out.remove(&(e.1, e.0)).is_none() {
                    out.insert(e, ());
                }
            }
        }
        let mut next: HashMap<u32, Vec<u32>> = HashMap::new();
        let mut starts: Vec<(u32, u32)> = out.into_keys().collect();
        starts.sort_unstable();
        for &(a, b) in &starts {
            next.entry(a).or_default().push(b);
        }
        let mut loops = Vec::new();
        for (a, _) in starts {
            let mut l = Vec::new();
            let mut at = a;
            while let Some(b) = next.get_mut(&at).and_then(Vec::pop) {
                l.push(self.points[at as usize]);
                at = b;
            }
            if l.len() > 2 {
                loops.push(l);
            }
        }
        loops
    }

    /// The openings of a housing given as its solid: the holes in its
    /// flat faces from which one looks out of the housing. Of several in
    /// line (a step in a bore) the outermost stays. Largest first.
    pub fn openings_of_solid(&self) -> Vec<Opening> {
        let mut found: Vec<Opening> = Vec::new();
        let eps = 1e-6 * self.diagonal();
        for face in &self.flat_faces().faces {
            let [a, b, c] = self.corners(face[0]);
            let Some(n) = unit(cross(sub(b, a), sub(c, a))) else {
                continue;
            };
            let loops = self.loops(face);
            if loops.len() < 2 {
                continue;
            }
            for l in &loops {
                let (area, at) = loop_area(l, n);
                // The rim runs the other way round a hole.
                if area >= 0.0 {
                    continue;
                }
                let from = along(at, n, eps);
                if self.inside(from) || self.tree.hit(from, n, f64::INFINITY) {
                    continue;
                }
                found.push(Opening {
                    at,
                    out: n,
                    radius: l.iter().map(|p| length(sub(*p, at))).fold(0.0, f64::max),
                    area: -area,
                    likely: false,
                });
            }
        }
        // One behind another in the same bore is a step inside it.
        let all = found.clone();
        found.retain(|o| {
            !all.iter().any(|q| {
                let d = sub(q.at, o.at);
                let ahead = dot(d, o.out);
                dot(q.out, o.out) > 0.999
                    && ahead > eps
                    && length(sub(d, o.out.map(|x| x * ahead))) < 0.5 * o.radius.min(q.radius)
            })
        });
        found.sort_by(|a, b| b.area.total_cmp(&a.area));
        let most = found.first().map_or(0.0, |o| o.area);
        for o in &mut found {
            o.likely = o.area > 0.15 * most;
        }
        found
    }

    /// The openings of a housing given as its flow space: its flat faces.
    /// Likely ports are both flat faces when there are two, else the pair
    /// of equal faces opposite each other that lies farthest apart.
    pub fn openings_of_flow(&self) -> Vec<Opening> {
        let mut found: Vec<Opening> = Vec::new();
        let least = 1e-4 * self.diagonal().powi(2);
        let flat = self.flat_faces();
        for (f, face) in flat.faces.iter().enumerate() {
            let (mut area, mut n, mut at) = (0.0, [0.0; 3], [0.0; 3]);
            for &t in face {
                let [a, b, c] = self.corners(t);
                let w = cross(sub(b, a), sub(c, a)).map(|x| 0.5 * x);
                let s = length(w);
                area += s;
                for k in 0..3 {
                    n[k] += w[k];
                    at[k] += s * (a[k] + b[k] + c[k]) / 3.0;
                }
            }
            let Some(out) = unit(n).filter(|_| area > least) else {
                continue;
            };
            // The strips of a faceted round wall are flat too, but join
            // their neighbours smoothly; an opening ends at sharp edges.
            if self.sharp_share(&flat, f, out) < 0.9 {
                continue;
            }
            let at = at.map(|x| x / area);
            let radius = face
                .iter()
                .flat_map(|&t| self.corners(t))
                .map(|p| length(sub(p, at)))
                .fold(0.0, f64::max);
            found.push(Opening {
                at,
                out,
                radius,
                area,
                likely: false,
            });
        }
        found.sort_by(|a, b| b.area.total_cmp(&a.area));
        if found.len() == 2 {
            found.iter_mut().for_each(|o| o.likely = true);
        } else {
            let mut best = (0.0, None);
            for i in 0..found.len() {
                for j in i + 1..found.len() {
                    let (a, b) = (&found[i], &found[j]);
                    let apart = dot(sub(a.at, b.at), a.out);
                    if dot(a.out, b.out) < -0.999
                        && (a.area - b.area).abs() < 0.02 * a.area
                        && apart > best.0
                    {
                        best = (apart, Some((i, j)));
                    }
                }
            }
            if let Some((i, j)) = best.1 {
                found[i].likely = true;
                found[j].likely = true;
            }
        }
        found
    }
}

/// The signed area of a flat loop about `n` and its centroid.
fn loop_area(l: &[Point], n: Point) -> (f64, Point) {
    let o = l[0];
    let (mut area, mut at) = (0.0, [0.0; 3]);
    for w in l[1..].windows(2) {
        let a = 0.5 * dot(cross(sub(w[0], o), sub(w[1], o)), n);
        area += a;
        for k in 0..3 {
            at[k] += a * (o[k] + w[0][k] + w[1][k]) / 3.0;
        }
    }
    if area.abs() > 0.0 {
        (area, at.map(|x| x / area))
    } else {
        (0.0, o)
    }
}
