//! Layers on the inner side of the wall of a body kept as a solid region.
//!
//! The columns go on through the wall: under every wall face of a column a
//! stack of prisms grows into the body, and the solid cells of the
//! background, which follow the columns down (`solid`), end below it. The
//! faces on the wall are common to the first layer of both sides.
//!
//! **Directions.** A foot goes to the point that lies at the depth t of the
//! stack below all wall faces that meet there: n·(q − p) = t for each of
//! their normals n. On a smooth wall that is the wall normal, at an edge of
//! the body the bisector, longer by 1 over the cosine, so that the stack
//! has the same depth on both sides of the edge. The depth is limited as
//! that of the outer stack, by the room inside the body (`thickness`).
//!
//! **Stacks.** The columns outside fan out at an edge of the body, those
//! inside run together: a wall face narrower than the depth beside the edge
//! would turn over. Wall faces whose stack closes up on its way down, or
//! that would lie on the wrong side of a neighbour, share one stack with
//! that neighbour ([`join`]). It has all their faces on the wall.

use super::WallBody;
use super::columns::{EDGE_COS, Fault, dedupe, meet, outline, unit, within};
use super::thickness::Thickness;
use crate::builder::MeshBuilder;
use crate::cut::ImplicitBody;
use crate::geometry::{add, cross, dot, norm, polygon_area_centroid, scale, sub};
use crate::layers::Foot;
use std::collections::{HashMap, HashSet};

type P3 = [f64; 3];

/// The longest way to a point below an edge, in depths of the stack (an
/// edge of about 45°).
const LONGEST: f64 = 2.6;

/// A stack keeps this part of its wall area at the bottom, or is joined.
const CLOSED: f64 = 0.4;
/// Smallest cosine between the side of two stacks and the line between
/// their centres.
const SIDE: f64 = 0.1;

/// The inside of a body: its fluid and solid sides exchanged.
pub(super) struct Inside<'a>(pub &'a dyn WallBody);

impl ImplicitBody for Inside<'_> {
    fn value(&self, x: P3) -> f64 {
        -self.0.value(x)
    }
    fn values(&self, x: &[P3], reach: &[f64]) -> Vec<f64> {
        self.0.values(x, reach).into_iter().map(|v| -v).collect()
    }
}

impl WallBody for Inside<'_> {
    fn closest(&self, x: P3) -> Option<Foot> {
        self.0.closest(x).map(|f| Foot {
            point: f.point,
            normal: scale(f.normal, -1.0),
        })
    }
}

/// The stack inside the body.
#[derive(Clone, Copy)]
pub(super) struct Stack<'a> {
    pub depth: &'a Thickness,
    /// The edges of the layers over the depth, from 0 (wall) to 1.
    pub fractions: &'a [f64],
}

/// A face on the wall between the first layers of both sides.
pub(super) struct WallFace {
    /// Its feet, turned with the normal into the body.
    pub ring: Vec<u32>,
    /// Its column.
    pub column: u32,
}

/// The points and the cells of the layers inside.
pub(super) struct Inner {
    count: usize,
    /// The points below a foot, from the wall inward; none where the stack
    /// has no depth.
    below: HashMap<u32, Vec<u32>>,
    /// Number of the stack of every wall face, `None` without depth.
    pub stack: Vec<Option<u32>>,
    /// The outline of every stack on the wall.
    outline: Vec<Vec<u32>>,
    /// Foot, direction into the body, depth and half the width of every
    /// stack.
    pub feet: Vec<(P3, P3, f64, P3)>,
}

impl Inner {
    /// Puts the points below the feet of the wall faces. `flat` are feet
    /// without a stack above, `planes` the normals of the mesh boundaries a
    /// foot lies on.
    pub fn new(
        walls: &[WallFace],
        stack: &Stack<'_>,
        flat: &HashSet<u32>,
        planes: &HashMap<u32, Vec<P3>>,
        points: &mut Vec<P3>,
    ) -> Self {
        let count = stack.fractions.len() - 1;
        let mut normals: HashMap<u32, Vec<P3>> = HashMap::new();
        let mut order: Vec<u32> = Vec::new();
        for w in walls {
            let Some(n) = unit(polygon_area_centroid(points, &w.ring).0) else {
                continue;
            };
            for &p in &w.ring {
                let v = normals.entry(p).or_insert_with(|| {
                    order.push(p);
                    Vec::new()
                });
                if !v.iter().any(|&o| dot(o, n) > 0.9999) {
                    v.push(n);
                }
            }
        }
        let mut ways: HashMap<u32, Way> = HashMap::new();
        for &p in &order {
            if flat.contains(&p) {
                continue;
            }
            let x = points[p as usize];
            let n = &normals[&p];
            let on = planes.get(&p).cloned().unwrap_or_default();
            if let Some(q) = down(x, n, stack.depth.at(x), &on) {
                let sharp = n
                    .iter()
                    .enumerate()
                    .any(|(i, a)| n[i + 1..].iter().any(|b| dot(*a, *b) < EDGE_COS));
                ways.insert(p, Way { q, sharp, on });
            }
        }
        spread(walls, points, &mut ways);
        let mut below: HashMap<u32, Vec<u32>> = HashMap::new();
        for p in order {
            let Some(w) = ways.get(&p) else { continue };
            let x = points[p as usize];
            let v = (1..=count)
                .map(|k| {
                    points.push(add(x, scale(w.q, stack.fractions[k])));
                    (points.len() - 1) as u32
                })
                .collect();
            below.insert(p, v);
        }
        let mut out = Self {
            count,
            below,
            stack: vec![None; walls.len()],
            outline: Vec::new(),
            feet: Vec::new(),
        };
        for (faces, ring) in join(walls, &out, points) {
            for w in faces {
                out.stack[w as usize] = Some(out.outline.len() as u32);
            }
            let f = 1.0 / ring.len() as f64;
            let (mut at, mut way) = ([0.0; 3], [0.0; 3]);
            for &p in &ring {
                let x = points[p as usize];
                at = add(at, scale(x, f));
                way = add(way, scale(sub(points[out.bottom(p) as usize], x), f));
            }
            let r = ring.iter().fold([0.0; 3], |a, &p| {
                let d = sub(points[p as usize], at);
                super::thickness::widest(a, scale(d, std::f64::consts::SQRT_2))
            });
            out.feet
                .push((at, unit(way).unwrap_or([0.0; 3]), norm(way), r));
            out.outline.push(ring);
        }
        out
    }

    /// Number of cells.
    pub fn cells(&self) -> usize {
        self.feet.len() * self.count
    }

    /// Cell `k` (0 at the wall) of a stack, counted from the first one.
    pub fn cell(&self, stack: u32, k: usize) -> u32 {
        stack * self.count as u32 + k as u32
    }

    /// The deepest cell of a stack.
    pub fn last(&self, stack: u32) -> u32 {
        self.cell(stack, self.count - 1)
    }

    fn at(&self, p: u32, k: usize) -> u32 {
        match self.below.get(&p) {
            Some(v) if k > 0 => v[k - 1],
            _ => p,
        }
    }

    /// The point at the bottom of the stack below a foot.
    pub fn bottom(&self, p: u32) -> u32 {
        self.at(p, self.count)
    }

    /// Puts in the faces of the stacks: those on the wall, between the
    /// layers and between neighbours. The first cell of the stacks is
    /// `first`, `above` gives the layer cell on the outside of a column and
    /// `border` the boundary an edge of the wall lies on.
    pub fn faces(
        &self,
        walls: &[WallFace],
        first: u32,
        above: &[u32],
        border: &HashMap<(u32, u32), &str>,
        points: &[P3],
        b: &mut MeshBuilder,
    ) -> Result<(), Fault> {
        let ring = |r: &[u32], k: usize| -> Vec<u32> {
            let mut q: Vec<u32> = r.iter().map(|&p| self.at(p, k)).collect();
            dedupe(&mut q);
            q
        };
        let mut open: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
        let mut pairs: Vec<((u32, u32), u32, Option<u32>)> = Vec::new();
        for (w, s) in walls.iter().zip(&self.stack) {
            if let Some(s) = *s {
                let me = first + self.cell(s, 0);
                b.add_interior(&w.ring, above[w.column as usize], me);
            }
        }
        for (s, r) in self.outline.iter().enumerate() {
            let s = s as u32;
            for k in 1..self.count {
                let q = ring(r, k);
                if q.len() >= 3 {
                    let me = first + self.cell(s, k);
                    b.add_interior(&q, me - 1, me);
                }
            }
            for i in 0..r.len() {
                let e = (r[i], r[(i + 1) % r.len()]);
                if self.bottom(e.0) == e.0 && self.bottom(e.1) == e.1 {
                    continue;
                }
                match open.get_mut(&(e.1, e.0)).and_then(|v| v.pop()) {
                    Some(o) if o == s => {}
                    Some(o) => pairs.push((e, s, Some(o))),
                    None => open.entry(e).or_default().push(s),
                }
            }
        }
        let mut lone: Vec<((u32, u32), u32)> = open
            .into_iter()
            .flat_map(|(e, v)| v.into_iter().map(move |s| (e, s)))
            .collect();
        lone.sort_unstable();
        pairs.extend(lone.into_iter().map(|(e, s)| (e, s, None)));
        for ((u, v), s, other) in pairs {
            for k in 0..self.count {
                let mut f = vec![
                    self.at(u, k),
                    self.at(v, k),
                    self.at(v, k + 1),
                    self.at(u, k + 1),
                ];
                dedupe(&mut f);
                if f.len() < 3 {
                    continue;
                }
                let me = first + self.cell(s, k);
                match (other, border.get(&(u, v))) {
                    (Some(o), _) => b.add_interior(&f, me, first + self.cell(o, k)),
                    (None, Some(name)) => b.add_boundary(&f, me, name),
                    (None, None) => {
                        let x = scale(add(points[u as usize], points[v as usize]), 0.5);
                        let r = self.feet[s as usize].3;
                        return Err(Fault {
                            what: "a side of a layer inside a solid body has no neighbour".into(),
                            places: vec![(x, r)],
                            inside: true,
                        });
                    }
                }
            }
        }
        Ok(())
    }
}

/// The way of a foot to the bottom of the stack.
struct Way {
    q: P3,
    /// On an edge or a corner of the body.
    sharp: bool,
    /// Normals of the mesh boundaries it stays on.
    on: Vec<P3>,
}

/// An edge of the wall keeps this part of its length at the bottom.
const KEEP: f64 = 0.3;

/// Moves the bottoms along the wall until no edge between two feet turns
/// round on the way down: next to an edge of the body, whose bottom moves in,
/// the others make room.
fn spread(walls: &[WallFace], points: &[P3], ways: &mut HashMap<u32, Way>) {
    let mut edges: Vec<(u32, u32)> = Vec::new();
    for w in walls {
        for i in 0..w.ring.len() {
            let (u, v) = (w.ring[i], w.ring[(i + 1) % w.ring.len()]);
            edges.push((u.min(v), u.max(v)));
        }
    }
    edges.sort_unstable();
    edges.dedup();
    let none = ([0.0; 3], true);
    let get = |ways: &HashMap<u32, Way>, p: u32| ways.get(&p).map_or(none, |w| (w.q, w.sharp));
    for _ in 0..SWEEPS {
        let mut any = false;
        for &(u, v) in &edges {
            let e = sub(points[v as usize], points[u as usize]);
            let l = norm(e);
            let Some(d) = unit(e) else { continue };
            let ((a, fa), (b, fb)) = (get(ways, u), get(ways, v));
            let lack = KEEP * l - l - dot(sub(b, a), d);
            if lack <= 1e-9 * l || (fa && fb) {
                continue;
            }
            let (wa, wb) = match (fa, fb) {
                (true, _) => (0.0, 1.0),
                (_, true) => (1.0, 0.0),
                _ => (0.5, 0.5),
            };
            for (p, by) in [(u, -wa * lack), (v, wb * lack)] {
                if let Some(w) = ways.get_mut(&p)
                    && by != 0.0
                {
                    w.q = add(w.q, within(scale(d, by), &w.on));
                }
            }
            any = true;
        }
        if !any {
            break;
        }
    }
}

/// Most sweeps of [`spread`].
const SWEEPS: usize = 60;

/// The way from the foot `x` to the bottom of a stack of the depth `t` below
/// the wall faces with the normals `n` (into the body), within the mesh
/// boundaries `on`.
fn down(x: P3, n: &[P3], t: f64, on: &[P3]) -> Option<P3> {
    let mean = unit(n.iter().fold([0.0; 3], |a, &n| add(a, n)))?;
    let mean = unit(within(mean, on))?;
    if t.is_nan() || t <= 0.0 {
        return None;
    }
    let planes: Vec<(P3, P3)> = n
        .iter()
        .filter_map(|&n| {
            let n = unit(within(n, on))?;
            Some((add(x, scale(n, t)), n))
        })
        .collect();
    let q = within(sub(meet(&planes, add(x, scale(mean, t))), x), on);
    let least = |v: P3| {
        planes
            .iter()
            .map(|p| dot(v, p.1))
            .fold(f64::INFINITY, f64::min)
    };
    if norm(q) <= LONGEST * t && least(q) > 0.3 * t {
        return Some(q);
    }
    let q = scale(mean, t);
    (least(q) > 0.05 * t).then_some(q)
}

/// The stacks: the wall faces of each and their common outline. Faces
/// without depth are left out.
fn join(walls: &[WallFace], inner: &Inner, points: &[P3]) -> Vec<(Vec<u32>, Vec<u32>)> {
    let bottom = |r: &[u32]| r.iter().map(|&p| inner.bottom(p)).collect::<Vec<u32>>();
    let area = |r: &[u32]| polygon_area_centroid(points, r);
    let mut of: Vec<u32> = vec![u32::MAX; walls.len()];
    let mut stacks: Vec<(Vec<u32>, Vec<u32>)> = Vec::new();
    let mut at: HashMap<(u32, u32), u32> = HashMap::new();
    for (i, w) in walls.iter().enumerate() {
        if !w.ring.iter().any(|&p| inner.bottom(p) != p) {
            continue;
        }
        of[i] = stacks.len() as u32;
        stacks.push((vec![i as u32], w.ring.clone()));
        for k in 0..w.ring.len() {
            at.insert((w.ring[k], w.ring[(k + 1) % w.ring.len()]), i as u32);
        }
    }
    let normal: Vec<P3> = walls
        .iter()
        .map(|w| unit(area(&w.ring).0).unwrap_or([0.0; 3]))
        .collect();
    let x = |p: u32| points[p as usize];
    // (joined ones stay about as wide as the others)
    let size = |s: &(Vec<u32>, Vec<u32>)| norm(area(&s.1).0);
    let mut all: Vec<f64> = stacks.iter().map(size).collect();
    all.sort_by(f64::total_cmp);
    let usual = all.get(all.len() / 2).copied().unwrap_or(0.0);
    // whether the stack needs a neighbour, and the neighbours in the order
    // in which to try them
    let wants = |s: u32, stacks: &[(Vec<u32>, Vec<u32>)], of: &[u32]| -> Vec<u32> {
        let r = &stacks[s as usize].1;
        let (top, low) = (area(r), area(&bottom(r)));
        let mut need = dot(top.0, low.0) < CLOSED * dot(top.0, top.0);
        let small = norm(top.0) < usual;
        // (the side to a neighbour is one face, all its edges together)
        let mut next: Vec<(P3, f64, u32)> = Vec::new();
        for i in 0..r.len() {
            let (u, v) = (r[i], r[(i + 1) % r.len()]);
            let Some(&w) = at.get(&(v, u)) else { continue };
            let o = of[w as usize];
            if o == s {
                continue;
            }
            let mine = at.get(&(u, v)).map_or([0.0; 3], |&m| normal[m as usize]);
            if dot(mine, normal[w as usize]) < EDGE_COS {
                continue;
            }
            let e = sub(x(inner.bottom(v)), x(inner.bottom(u)));
            let l = norm(sub(x(v), x(u)));
            match next.iter_mut().find(|n| n.2 == o) {
                Some(n) => {
                    n.0 = add(n.0, e);
                    n.1 += l;
                }
                None => next.push((e, l, o)),
            }
        }
        let mut next: Vec<(bool, f64, u32)> = next
            .into_iter()
            .map(|(e, l, o)| {
                let side = cross(e, low.0);
                let d = sub(area(&bottom(&stacks[o as usize].1)).1, low.1);
                (dot(d, side) < SIDE * norm(d) * norm(side), l, o)
            })
            .collect();
        need |= small && next.iter().any(|n| n.0);
        if !need {
            return Vec::new();
        }
        next.sort_by(|a, b| b.0.cmp(&a.0).then(b.1.total_cmp(&a.1)).then(a.2.cmp(&b.2)));
        next.into_iter().map(|n| n.2).collect()
    };
    for _ in 0..PASSES {
        let mut any = false;
        for s in 0..stacks.len() as u32 {
            if stacks[s as usize].0.is_empty() {
                continue;
            }
            for o in wants(s, &stacks, &of) {
                if size(&stacks[s as usize]) + size(&stacks[o as usize]) > WIDEST * usual {
                    continue;
                }
                let both = [
                    stacks[s as usize].1.as_slice(),
                    stacks[o as usize].1.as_slice(),
                ];
                let Some(ring) = outline(&both) else { continue };
                let faces = std::mem::take(&mut stacks[o as usize].0);
                for &w in &faces {
                    of[w as usize] = s;
                }
                let me = &mut stacks[s as usize];
                me.0.extend(faces);
                me.1 = ring;
                any = true;
                break;
            }
        }
        if !any {
            break;
        }
    }
    stacks.retain(|s| !s.0.is_empty());
    stacks
}

/// Largest wall area of a joined stack, in those of the median wall face.
const WIDEST: f64 = 3.0;

/// Most rounds of joining stacks.
const PASSES: usize = 6;
