//! A housing's surface as a body one can ask questions of (PS-28): how
//! far a point is from it, on which side the point lies, and where its
//! flat openings are.
//!
//! Distance, side and sight lines are those of `mesh-query`, the crate
//! FoehnCraft cuts its bodies with. The side comes from the generalized
//! winding number, so a surface with small cracks still has an inside.

use mesh_query::Surface;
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

/// Some triangles of a body with the queries of the crate shared with
/// FoehnCraft and MurmelCraft.
#[derive(Clone, Debug)]
pub(crate) struct Tree(Surface);

impl Tree {
    pub(crate) fn new(triangles: &[[Point; 3]]) -> Self {
        Self(Surface::new(triangles))
    }

    /// The distance to the nearest triangle, at most `cap`; infinite
    /// without triangles (and `cap` infinite).
    pub(crate) fn distance(&self, p: Point, cap: f64) -> f64 {
        (self.0.bvh().closest_within(p, cap)).map_or(cap, |c| c.distance)
    }

    /// Whether `p` lies inside, by the generalized winding number.
    pub(crate) fn inside(&self, p: Point) -> bool {
        self.0.inside(p)
    }

    /// Whether a triangle lies strictly between `p` and `q`.
    pub(crate) fn between(&self, p: Point, q: Point) -> bool {
        self.0.bvh().occluded(p, q)
    }

    /// Whether the ray from `p` along `d` meets a triangle.
    pub(crate) fn ahead(&self, p: Point, d: Point) -> bool {
        self.0.bvh().ray_first_hit(p, d).is_some()
    }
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
        let tree = Tree::new(&triangles.iter().map(corners).collect::<Vec<_>>());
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
        (0..3).all(|k| p[k] >= self.lo[k] && p[k] <= self.hi[k]) && self.tree.inside(p)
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
                if self.inside(from) || self.tree.ahead(from, n) {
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
