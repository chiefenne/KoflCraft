//! The outline divided into nodes, and the quad layers at its walls
//! (PL-09 to PL-13).
//!
//! Each run of edges with a layer specification is a chain of columns. A
//! column leaves its wall node along the wall normal; at a corner along the
//! bisector, stretched so that the layers stay parallel to both walls; at a
//! convex corner sharper than `fan_above` a fan of columns shares the
//! corner node (PL-12). Where a chain ends at an edge without layers, its
//! last column runs along that edge, so the stack ends on it (PL-13); where
//! that edge runs on along the wall (a symmetry line in front of a plate),
//! the last column stands square on the wall and the side of the stack is
//! left to the triangles.
//!
//! A column is squeezed, all its layers evenly and the count kept (PL-11),
//! until three things hold: a ray along it reaches the next boundary only
//! after the column and the room the other side needs, the thickness
//! changes slowly along the wall, and no cell of it is folded or meets
//! another column, another stack or the outline, tested with the columns a
//! quarter taller than they are built.

use std::collections::BTreeMap;

use super::outline::Prepared;
use super::size::SizeField;
use super::tree::{Tree, segments_meet};
use super::{
    BoundaryEdge, Curve, LayerSpec, Options, P2, Refusal, add, cross, dist, dot, left, scale, sub,
    turned, unit,
};

/// A stretch of wall where the layers were squeezed (PL-11).
#[derive(Clone, Debug, PartialEq)]
pub struct Squeezed {
    /// Where the layers are thinnest.
    pub at: P2,
    pub boundary: usize,
    /// The share of the height asked for that was built there.
    pub factor: f64,
    /// The first layer's height there.
    pub first_height: f64,
    /// How much wall is squeezed around it.
    pub length: f64,
}

/// A turn of a wall above this (radians, 10°) is a corner in the report.
const REPORTED: f64 = 0.1745;

/// A corner inside a layered wall and what it got (PL-12).
#[derive(Clone, Debug, PartialEq)]
pub struct Corner {
    pub at: P2,
    pub boundary: usize,
    /// The turn of the wall, in degrees: positive into the material (a
    /// corner like the inside of a box), negative away from it.
    pub turn_degrees: f64,
    /// The sectors of the fan; 0 for one column on the bisector.
    pub fan_sectors: usize,
}

/// Where a boundary edge of the mesh lies on its curve: the loop and the
/// edge of the prepared outline, and the parameters of its two nodes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Piece {
    pub loop_index: usize,
    pub edge: usize,
    pub t: [f64; 2],
}

/// The outline with its layers, ready for the triangles.
pub struct Layered {
    pub nodes: Vec<P2>,
    pub cells: Vec<Vec<usize>>,
    pub boundary: Vec<BoundaryEdge>,
    /// Where each boundary edge lies on its curve, in the order of
    /// `boundary`.
    pub pieces: Vec<Piece>,
    /// Per node: the growth of the stack it belongs to when it is a layer
    /// node above its wall, 0 for every other node. A node that is put on
    /// a column between two layers needs it (the all-quad mesh splits
    /// every cell once).
    pub growth: Vec<f64>,
    /// The loops around what is left, the material on the left.
    pub core: Vec<Vec<usize>>,
    pub squeezed: Vec<Squeezed>,
    pub corners: Vec<Corner>,
    /// The stacks, chain by chain: what a mesher needs that sets columns
    /// of its own between these.
    pub strips: Vec<Strip>,
}

/// The stacks over one chain of edges with layers.
#[derive(Clone, Debug, Default)]
pub struct Strip {
    pub loop_index: usize,
    /// The chain is the whole loop: its last column is followed by its
    /// first.
    pub closed: bool,
    /// The nodes of each column from the wall to the top. The columns of
    /// a fan share the first.
    pub columns: Vec<Vec<usize>>,
    /// The edge of the loop each column stands on, the parameter of its
    /// foot there, and the boundary of that edge.
    pub feet: Vec<Foot>,
}

/// Where a column stands.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Foot {
    pub edge: usize,
    pub t: f64,
    pub boundary: usize,
    /// The column runs along an edge without layers, which ends the
    /// chain there.
    pub along: bool,
}

/// Parameters between t0 and t1 that divide a curve into cells of the
/// field's size: at least `least` cells, the first parameter t0 and the
/// last t1.
pub fn divide(curve: &Curve, t0: f64, t1: f64, field: &SizeField, least: usize) -> Vec<f64> {
    divide_by(curve, t0, t1, |p| field.at(p), least)
}

/// [`divide`] with any size.
fn divide_by(curve: &Curve, t0: f64, t1: f64, size: impl Fn(P2) -> f64, least: usize) -> Vec<f64> {
    let length = curve.length() * (t1 - t0);
    if !(length.is_finite() && length > 0.0) {
        return vec![t0, t1];
    }
    // the number of cells up to each station, by the trapezoid rule on
    // steps of a quarter of the size
    let mut stations = vec![(t0, 0.0)];
    let mut t = t0;
    let mut cells = 0.0;
    let mut h0 = size(curve.point(t0));
    while t < t1 && stations.len() < 2_000_000 {
        let step = (0.25 * h0 / curve.length()).max(1e-7 * (t1 - t0));
        let next = (t + step).min(t1);
        let h1 = size(curve.point(next));
        cells += (next - t) * curve.length() * 0.5 * (1.0 / h0 + 1.0 / h1);
        t = next;
        h0 = h1;
        stations.push((t, cells));
    }
    let n = (cells.round() as usize).max(least).max(1);
    let mut out = Vec::with_capacity(n + 1);
    out.push(t0);
    let mut k = 0;
    for i in 1..n {
        let want = cells * i as f64 / n as f64;
        while k + 1 < stations.len() && stations[k + 1].1 < want {
            k += 1;
        }
        let (ta, ca) = stations[k];
        let (tb, cb) = stations[(k + 1).min(stations.len() - 1)];
        let f = if cb > ca {
            (want - ca) / (cb - ca)
        } else {
            0.0
        };
        out.push(ta + f * (tb - ta));
    }
    out.push(t1);
    out
}

/// The fewest cells of an edge: an arc keeps its shape.
fn least_cells(curve: &Curve) -> usize {
    match curve {
        Curve::Arc { sweep, .. } => (sweep.abs() / (std::f64::consts::PI / 3.0)).ceil() as usize,
        _ => 1,
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Path {
    /// Straight from the base along `dir`, the heights times `stretch`.
    Straight { dir: P2, stretch: f64 },
    /// Along the curve of edge `edge`: from its start, or backwards from
    /// its end.
    Along {
        edge: usize,
        from_start: bool,
        stretch: f64,
    },
}

#[derive(Clone, Debug)]
struct Column {
    base: P2,
    path: Path,
    spec: LayerSpec,
    /// The share of the height that is built.
    f: f64,
    /// Where the base lies along its chain.
    s: f64,
    edge: usize,
    t: f64,
    boundary: usize,
    /// The same base as the column before (a fan).
    shares_base: bool,
    /// How far the top stands aside of the base along the wall, as a
    /// share of the column's height: the column leaves the wall at right
    /// angles and bends over on its way up.
    bend: f64,
}

struct Chain {
    loop_index: usize,
    closed: bool,
    columns: Vec<Column>,
    /// The first and last edge of the chain in its loop.
    edges: [usize; 2],
    length: f64,
}

/// The slope of the layer thickness along a wall.
const SLOPE: f64 = 0.5;
/// How much the first layer's height changes from one column to the
/// next, as a share of that height and of the cell's height over its
/// length. A cell of length L whose ends are h and h + dh high has its
/// centre L dh / (12 h) from the middle; seen from the wall edge, half a
/// height away, that is an angle of atan(L dh / (6 h h)) off the normal,
/// which a flow solver counts as non-orthogonality at the wall. 1.6 keeps
/// it at 15 degrees.
const TAPER: f64 = 1.6;
/// The share of the way to the next boundary a column may take when that
/// boundary has layers too, and when it has none.
const SHARE: [f64; 2] = [0.35, 0.7];
/// Columns are tested this much taller than they are built.
const MARGIN: f64 = 1.25;

impl Column {
    /// The height of the first k layers, of `layers` in all.
    fn height(&self, k: usize, margin: f64) -> f64 {
        self.f * margin * self.spec.height(k)
    }

    fn point(&self, k: usize, margin: f64, loops: &[super::Loop], li: usize) -> P2 {
        if k == 0 {
            return self.base;
        }
        let h = self.height(k, margin);
        match self.path {
            Path::Straight { dir, stretch } => {
                let p = add(self.base, scale(dir, stretch * h));
                if self.bend == 0.0 {
                    return p;
                }
                // aside by the square of the height: nothing at the wall,
                // `bend` times the height at the top
                let full = self.f * self.spec.total();
                add(p, scale([dir[1], -dir[0]], self.bend * h * h / full))
            }
            Path::Along {
                edge,
                from_start,
                stretch,
            } => {
                let c = &loops[li].edges[edge].curve;
                let t = (stretch * h / c.length()).min(1.0);
                c.point(if from_start { t } else { 1.0 - t })
            }
        }
    }
}

fn spec_between(a: LayerSpec, b: LayerSpec) -> LayerSpec {
    LayerSpec {
        first: 0.5 * (a.first + b.first),
        growth: 0.5 * (a.growth + b.growth),
        count: a.count.max(b.count),
    }
}

/// The thickness of every column limited to a slope along the chain.
fn limit_slope(chain: &mut Chain) {
    let n = chain.columns.len();
    if n < 2 {
        return;
    }
    let width = |c: &Column| c.f * c.spec.total();
    let sweeps = if chain.closed { 2 } else { 1 };
    for _ in 0..sweeps {
        for forward in [true, false] {
            let range: Vec<usize> = if forward {
                (0..n).collect()
            } else {
                (0..n).rev().collect()
            };
            let mut before: Option<usize> = if chain.closed {
                range.last().copied()
            } else {
                None
            };
            for &i in &range {
                if let Some(j) = before {
                    let mut ds = (chain.columns[i].s - chain.columns[j].s).abs();
                    if chain.closed {
                        ds = ds.min(chain.length - ds);
                    }
                    let most = width(&chain.columns[j]) + SLOPE * ds;
                    // the first layer: a long flat cell whose two ends
                    // differ in height has its centre far from the middle
                    // of its wall edge
                    let first = chain.columns[j].f * chain.columns[j].spec.first;
                    let first = if ds > 0.0 {
                        first * (1.0 + TAPER * first / ds)
                    } else {
                        f64::INFINITY
                    };
                    let c = &mut chain.columns[i];
                    if c.f * c.spec.total() > most {
                        c.f = most / c.spec.total();
                    }
                    if c.f * c.spec.first > first {
                        c.f = first / c.spec.first;
                    }
                }
                before = Some(i);
            }
        }
    }
}

/// The most the top of a column stands aside of its base to even out the
/// tops, as a share of the column's height.
const BEND: f64 = 0.27;

/// Bend the straight columns of a chain so that the pieces of its top
/// change evenly in length. Where a convex bend meets a straight wall the
/// tops of the bend are spread out and those of the wall are not, and the
/// top would jump from long pieces to short ones; the triangles on it
/// would be as uneven. Each top moves along the wall towards the middle of
/// its two neighbours, by at most [`BEND`] of the column's height.
///
/// The column is bent, not leant: it leaves the wall at right angles and
/// stands aside by the square of the height. The cells at the wall are
/// the flattest and carry the steepest gradients of the flow; a column
/// leaning there by 20° is 20° of non-orthogonality at the wall, and on a
/// curved wall two leaning columns give a long cell ends of different
/// height besides. Bent, the first cell of a stack of many layers stands
/// within a degree of the normal, and the slant is left to the top cells,
/// which are nearly as wide as high.
fn even_tops(chain: &mut Chain) {
    let n = chain.columns.len();
    if n < 3 {
        return;
    }
    // the wall normal and the height of each column that may bend
    let free: Vec<Option<(P2, f64)>> = chain
        .columns
        .iter()
        .enumerate()
        .map(|(i, c)| match c.path {
            Path::Straight { dir, stretch }
                if !c.shares_base
                    && !chain.columns[(i + 1) % n].shares_base
                    && (stretch - 1.0).abs() < 1e-9 =>
            {
                Some((dir, c.f * c.spec.total()))
            }
            _ => None,
        })
        .collect();
    let top = |c: &Column| match c.path {
        Path::Straight { dir, stretch } => {
            let h = c.f * c.spec.total();
            Some(add(
                add(c.base, scale(dir, stretch * h)),
                scale([dir[1], -dir[0]], c.bend * h),
            ))
        }
        Path::Along { .. } => None,
    };
    for _ in 0..12 {
        for i in 0..n {
            let Some((normal, height)) = free[i] else {
                continue;
            };
            if !chain.closed && (i == 0 || i + 1 == n) {
                continue;
            }
            let (before, after) = (&chain.columns[(i + n - 1) % n], &chain.columns[(i + 1) % n]);
            let (Some(a), Some(b), Some(p)) = (top(before), top(after), top(&chain.columns[i]))
            else {
                continue;
            };
            // along the wall's direction at this column only
            let along = [normal[1], -normal[0]];
            let shift = 0.5 * dot(sub(scale(add(a, b), 0.5), p), along);
            let c = &mut chain.columns[i];
            let aside = dot(sub(add(p, scale(along, shift)), c.base), along);
            c.bend = (aside / height.max(1e-300)).clamp(-BEND, BEND);
        }
    }
}

/// The widest angle between a wall and the edge without layers beside it
/// at which the stack still ends on that edge (135°). On a wider one, an
/// edge that runs on along the wall like a symmetry line in front of a
/// plate, the last column would lie flat on the wall; there the stack
/// ends square on the wall and its side is left to the triangles, which
/// get a wedge of 45° or more between it and the edge.
const ALONG: f64 = 2.356_194_490_192_345;

/// How a stack ends at the corner where a wall meets an edge without
/// layers. `first` and `second` leave the corner along the two edges, the
/// inside of the outline between them, counter-clockwise from `first`.
/// `Some`: the last column runs along the edge, its heights stretched by
/// this factor; `None`: it stands square on the wall.
fn along_edge(first: P2, second: P2) -> Option<f64> {
    let angle = cross(first, second).atan2(dot(first, second));
    (angle > 0.0 && angle <= ALONG).then(|| (1.0 / angle.sin().max(1e-12)).min(3.0))
}

/// Whether the corners of a cell turn left, each of them.
fn convex(points: &[P2]) -> bool {
    let n = points.len();
    (0..n).all(|i| {
        let (a, b, c) = (points[i], points[(i + 1) % n], points[(i + 2) % n]);
        let (u, v) = (sub(b, a), sub(c, b));
        cross(u, v) > 1e-9 * (dot(u, u) * dot(v, v)).sqrt()
    })
}

/// The sizes asked at corners for the sake of the layers.
///
/// At a sharp convex corner that gets a fan: a tenth of the height of the
/// layers there. The fan's cells are as wide as the layers are tall, so
/// the cells along the wall beside it must be small too, or the mesh would
/// jump from the fan's slivers to long wall cells.
///
/// Where a stack ends with its side open (see [`along_edge`]): the height
/// of its last layer. The top of the stack starts at the top of that side,
/// and a top piece many times longer than the side's pieces would leave
/// the triangles in the corner between them flat.
pub fn corner_sizes(prepared: &Prepared, options: &Options) -> Vec<(P2, f64)> {
    let spec_of = |boundary: usize| {
        options
            .layers
            .get(boundary)
            .copied()
            .flatten()
            .filter(|s| s.count > 0 && s.first > 0.0 && s.growth > 0.0)
    };
    let last_layer = |s: LayerSpec| s.height(s.count) - s.height(s.count - 1);
    let mut out = Vec::new();
    for l in &prepared.loops {
        let n = l.edges.len();
        for e in 0..n {
            let p = (e + n - 1) % n;
            let (t_in, t_out) = (l.edges[p].curve.tangent(1.0), l.edges[e].curve.tangent(0.0));
            let at = l.edges[e].curve.start();
            match (spec_of(l.edges[p].boundary), spec_of(l.edges[e].boundary)) {
                (Some(a), Some(b)) => {
                    let turn = cross(t_in, t_out).atan2(dot(t_in, t_out));
                    if turn < -options.fan_above {
                        out.push((at, 0.1 * spec_between(a, b).total()));
                    }
                }
                // a chain starts here, or ends here
                (None, Some(s)) | (Some(s), None) => {
                    if along_edge(t_out, scale(t_in, -1.0)).is_none() {
                        out.push((at, last_layer(s)));
                    }
                }
                (None, None) => {}
            }
        }
    }
    out
}

/// How a fan at a sharp convex corner is divided.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fan {
    /// The sectors are as wide at the top as the size asked there,
    /// between these two angles (radians).
    pub sector: [f64; 2],
    /// No sector is narrower than `sector[0]`: the count is rounded down
    /// where it would be. A fan has two sectors at least.
    pub keep_narrowest: bool,
}

/// The fan of the mesh of triangles and quad layers: sectors of 10° to
/// 30°.
pub const FAN: Fan = Fan {
    sector: [0.174_532_925_199_432_95, 0.523_598_775_598_298_8],
    keep_narrowest: false,
};

pub fn build(
    prepared: &Prepared,
    field: &SizeField,
    options: &Options,
) -> Result<Layered, Refusal> {
    build_with(prepared, field, options, FAN)
}

/// [`build`] with the fans divided as `fan` says.
pub fn build_with(
    prepared: &Prepared,
    field: &SizeField,
    options: &Options,
    fan: Fan,
) -> Result<Layered, Refusal> {
    let spec_of = |boundary: usize| -> Option<LayerSpec> {
        options
            .layers
            .get(boundary)
            .copied()
            .flatten()
            .filter(|s| s.count > 0 && s.first > 0.0 && s.growth > 0.0)
    };
    let loops = &prepared.loops;
    // the parameters of the nodes of every layered edge
    let mut params: Vec<Vec<Option<Vec<f64>>>> = Vec::new();
    for l in loops {
        params.push(
            l.edges
                .iter()
                .map(|e| {
                    spec_of(e.boundary)
                        .map(|_| divide(&e.curve, 0.0, 1.0, field, least_cells(&e.curve)))
                })
                .collect(),
        );
    }
    let mut corners = Vec::new();
    let mut chains: Vec<Chain> = Vec::new();
    for (li, l) in loops.iter().enumerate() {
        let n = l.edges.len();
        let layered: Vec<bool> = l
            .edges
            .iter()
            .map(|e| spec_of(e.boundary).is_some())
            .collect();
        if !layered.iter().any(|&x| x) {
            continue;
        }
        let closed = layered.iter().all(|&x| x);
        // the first edges of the chains
        let starts: Vec<usize> = if closed {
            vec![0]
        } else {
            (0..n)
                .filter(|&e| layered[e] && !layered[(e + n - 1) % n])
                .collect()
        };
        for first in starts {
            let mut edges = vec![first];
            while !closed && layered[(edges[edges.len() - 1] + 1) % n] {
                edges.push((edges[edges.len() - 1] + 1) % n);
            }
            if closed {
                edges = (0..n).collect();
            }
            let mut columns: Vec<Column> = Vec::new();
            let mut s = 0.0;
            for (ci, &e) in edges.iter().enumerate() {
                let curve = &l.edges[e].curve;
                let boundary = l.edges[e].boundary;
                let Some(spec) = spec_of(boundary) else {
                    continue;
                };
                let Some(ts) = params[li][e].as_ref() else {
                    continue;
                };
                let last_edge = ci + 1 == edges.len();
                let cells = ts.len() - 1;
                for (k, &t) in ts.iter().enumerate() {
                    if k == cells && (closed || !last_edge) {
                        break;
                    }
                    let base = if k == 0 {
                        curve.start()
                    } else if k == cells {
                        curve.end()
                    } else {
                        curve.point(t)
                    };
                    let here = s + t * curve.length();
                    let column = |path: Path, spec: LayerSpec, shares_base: bool| Column {
                        base,
                        path,
                        spec,
                        f: 1.0,
                        s: here,
                        edge: e,
                        t,
                        boundary,
                        shares_base,
                        bend: 0.0,
                    };
                    // the two ends of an open chain run along the edges
                    // without layers beside them, or stand square on the
                    // wall with their side open where such an edge runs
                    // on along the wall
                    if !closed && k == 0 && ci == 0 {
                        let p = (e + n - 1) % n;
                        let wall = curve.tangent(0.0);
                        let back = scale(l.edges[p].curve.tangent(1.0), -1.0);
                        columns.push(column(
                            match along_edge(wall, back) {
                                Some(stretch) => Path::Along {
                                    edge: p,
                                    from_start: false,
                                    stretch,
                                },
                                None => Path::Straight {
                                    dir: left(wall),
                                    stretch: 1.0,
                                },
                            },
                            spec,
                            false,
                        ));
                        continue;
                    }
                    if !closed && k == cells && last_edge {
                        let q = (e + 1) % n;
                        let wall = curve.tangent(1.0);
                        let on = l.edges[q].curve.tangent(0.0);
                        columns.push(column(
                            match along_edge(on, scale(wall, -1.0)) {
                                Some(stretch) => Path::Along {
                                    edge: q,
                                    from_start: true,
                                    stretch,
                                },
                                None => Path::Straight {
                                    dir: left(wall),
                                    stretch: 1.0,
                                },
                            },
                            spec,
                            false,
                        ));
                        continue;
                    }
                    let (t_in, spec) = if k == 0 {
                        let p = (e + n - 1) % n;
                        let before = spec_of(l.edges[p].boundary).unwrap_or(spec);
                        (l.edges[p].curve.tangent(1.0), spec_between(before, spec))
                    } else {
                        (curve.tangent(t), spec)
                    };
                    let t_out = curve.tangent(t);
                    let turn = cross(t_in, t_out).atan2(dot(t_in, t_out));
                    if turn < -options.fan_above {
                        // a fan: its sectors as wide at the top as the
                        // size asked there, between 10° and 30°
                        let across = field.at(base) / spec.total() + field.rate;
                        let step = across.clamp(fan.sector[0], fan.sector[1]);
                        let mut sectors = ((-turn / step).ceil() as usize).max(2);
                        if fan.keep_narrowest && -turn / (sectors as f64) < fan.sector[0] {
                            sectors = ((-turn / fan.sector[0]).floor() as usize).max(2);
                        }
                        for i in 0..=sectors {
                            let dir = turned(left(t_in), turn * i as f64 / sectors as f64);
                            columns.push(column(Path::Straight { dir, stretch: 1.0 }, spec, i > 0));
                        }
                        corners.push(Corner {
                            at: base,
                            boundary,
                            turn_degrees: turn.to_degrees(),
                            fan_sectors: sectors,
                        });
                    } else {
                        let dir = unit(add(left(t_in), left(t_out)));
                        let stretch = (1.0 / (0.5 * turn).cos().max(1e-12)).min(3.0);
                        // a real corner, not the small break where two
                        // curves of one smooth wall meet
                        if turn.abs() > REPORTED {
                            corners.push(Corner {
                                at: base,
                                boundary,
                                turn_degrees: turn.to_degrees(),
                                fan_sectors: 0,
                            });
                        }
                        columns.push(column(Path::Straight { dir, stretch }, spec, false));
                    }
                }
                s += curve.length();
            }
            // one count for the whole chain
            let count = columns.iter().map(|c| c.spec.count).max().unwrap_or(0);
            for c in &mut columns {
                c.spec.count = count;
            }
            chains.push(Chain {
                loop_index: li,
                closed,
                columns,
                edges: [edges[0], edges[edges.len() - 1]],
                length: s,
            });
        }
    }

    // what a ray along each column allows, and what the wall's own
    // curvature allows
    let reach = 4.0 * prepared.diagonal;
    let own = |li: usize, c: &Column, j: usize| -> bool {
        let s = &prepared.samples[j];
        if s.loop_index != li {
            return false;
        }
        let n = loops[li].edges.len();
        let eps = 1e-12;
        (s.edge == c.edge && s.t[0] <= c.t + eps && c.t <= s.t[1] + eps)
            || (c.t <= eps && s.edge == (c.edge + n - 1) % n && s.t[1] >= 1.0 - eps)
            || (c.t >= 1.0 - eps && s.edge == (c.edge + 1) % n && s.t[0] <= eps)
    };
    // the two ends of an edge without layers share it
    let mut ends_on: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for chain in &chains {
        for c in &chain.columns {
            if let Path::Along { edge, .. } = c.path {
                *ends_on.entry((chain.loop_index, edge)).or_insert(0) += 1;
            }
        }
    }
    for chain in &mut chains {
        let li = chain.loop_index;
        for c in &mut chain.columns {
            let total = c.spec.total();
            match c.path {
                Path::Straight { dir, stretch } => {
                    if let Some((t, j)) = prepared.tree.ray(c.base, dir, reach, |j| own(li, c, j)) {
                        let s = &prepared.samples[j];
                        let other = loops[s.loop_index].edges[s.edge].boundary;
                        let share = SHARE[usize::from(spec_of(other).is_none())];
                        c.f = c.f.min(share * t / (stretch * total));
                    }
                    let k = loops[li].edges[c.edge].curve.curvature(c.t);
                    if k > 0.0 && c.t > 0.0 {
                        c.f = c.f.min(0.6 / (k * total));
                    }
                }
                Path::Along { edge, stretch, .. } => {
                    let both = ends_on.get(&(li, edge)).copied().unwrap_or(1) > 1;
                    let share = SHARE[usize::from(!both)];
                    let length = loops[li].edges[edge].curve.length();
                    c.f = c.f.min(share * length / (stretch * total));
                }
            }
        }
    }

    for chain in &mut chains {
        limit_slope(chain);
        even_tops(chain);
    }

    // squeeze until no cell is folded and nothing meets
    let mut rounds = 0;
    loop {
        rounds += 1;
        for chain in &mut chains {
            limit_slope(chain);
        }
        // every column's points, as built and with the margin
        let mut bad: Vec<Vec<bool>> = chains
            .iter()
            .map(|c| vec![false; c.columns.len()])
            .collect();
        let mut segments: Vec<[P2; 2]> = Vec::new();
        // (chain, column, column or the same, whether a front piece)
        let mut owners: Vec<(usize, usize, usize, bool)> = Vec::new();
        for (ci, chain) in chains.iter().enumerate() {
            let li = chain.loop_index;
            let n = chain.columns.len();
            let count = chain.columns.first().map_or(0, |c| c.spec.count);
            let built: Vec<Vec<P2>> = chain
                .columns
                .iter()
                .map(|c| (0..=count).map(|k| c.point(k, 1.0, loops, li)).collect())
                .collect();
            let tops: Vec<P2> = chain
                .columns
                .iter()
                .map(|c| c.point(count, MARGIN, loops, li))
                .collect();
            let pairs = if chain.closed { n } else { n.saturating_sub(1) };
            for i in 0..pairs {
                let j = (i + 1) % n;
                for k in 0..count {
                    let cell: Vec<P2> = if chain.columns[j].shares_base && k == 0 {
                        vec![built[i][0], built[j][1], built[i][1]]
                    } else {
                        vec![built[i][k], built[j][k], built[j][k + 1], built[i][k + 1]]
                    };
                    if !convex(&cell) {
                        bad[ci][i] = true;
                        bad[ci][j] = true;
                        break;
                    }
                }
                segments.push([tops[i], tops[j]]);
                owners.push((ci, i, j, true));
            }
            for (i, c) in chain.columns.iter().enumerate() {
                if matches!(c.path, Path::Straight { .. }) {
                    if c.bend == 0.0 || count == 0 {
                        segments.push([c.base, tops[i]]);
                        owners.push((ci, i, i, false));
                    } else {
                        // a bent column, piece by piece
                        for k in 0..count {
                            let to = if k + 1 == count {
                                tops[i]
                            } else {
                                built[i][k + 1]
                            };
                            segments.push([built[i][k], to]);
                            owners.push((ci, i, i, false));
                        }
                    }
                }
            }
        }
        let tree = Tree::new(segments, Vec::new());
        for (i, s) in tree.segments.iter().enumerate() {
            let [a, b] = *s;
            let lo = [a[0].min(b[0]), a[1].min(b[1])];
            let hi = [a[0].max(b[0]), a[1].max(b[1])];
            let (ci, c0, c1, front) = owners[i];
            let mut hit = false;
            tree.near(lo, hi, |j| {
                if j > i {
                    let [c, d] = tree.segments[j];
                    if segments_meet(a, b, c, d, false) {
                        hit = true;
                        let (cj, d0, d1, _) = owners[j];
                        bad[cj][d0] = true;
                        bad[cj][d1] = true;
                    }
                }
            });
            // against the outline: a front piece is drawn in a little at
            // its ends, which may lie on an edge without layers
            let (a2, b2) = if front {
                let d = scale(sub(b, a), 1e-6);
                (add(a, d), sub(b, d))
            } else {
                (a, b)
            };
            let li = chains[ci].loop_index;
            prepared.tree.near(lo, hi, |j| {
                if hit {
                    return;
                }
                let column = &chains[ci].columns[c0];
                if !front && own(li, column, j) {
                    return;
                }
                let [c, d] = prepared.tree.segments[j];
                if segments_meet(a2, b2, c, d, true) {
                    hit = true;
                }
            });
            if hit {
                bad[ci][c0] = true;
                bad[ci][c1] = true;
            }
        }
        let mut any = false;
        for (ci, chain) in chains.iter_mut().enumerate() {
            for (i, c) in chain.columns.iter_mut().enumerate() {
                if bad[ci][i] {
                    any = true;
                    c.f *= 0.8;
                    if c.f < 1e-3 || rounds > 200 {
                        return Err(Refusal::new(
                            "the wall layers do not fit here, even squeezed to a thousandth of their height: the wall is too close to another wall or too sharply bent; set fewer or thinner layers for this wall, or none",
                            Some(c.base),
                        ));
                    }
                }
            }
        }
        if !any {
            break;
        }
    }

    // the nodes and cells of the layers
    let mut nodes: Vec<P2> = Vec::new();
    let mut growth: Vec<f64> = Vec::new();
    let mut cells: Vec<Vec<usize>> = Vec::new();
    let mut boundary: Vec<BoundaryEdge> = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut squeezed = Vec::new();
    let mut strips = Vec::new();
    // the stack on an edge without layers, at its start and at its end:
    // its top node and the parameter of the edge there
    let mut stack_at_start: BTreeMap<(usize, usize), (usize, f64)> = BTreeMap::new();
    let mut stack_at_end: BTreeMap<(usize, usize), (usize, f64)> = BTreeMap::new();
    // a stack that stands square at the end of an edge without layers, or
    // at its start: its last column from the wall to the top
    let mut side_at_end: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    let mut side_at_start: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    // the tops of each chain, by the chain's first edge
    let mut tops_of: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for chain in &chains {
        let li = chain.loop_index;
        let n = chain.columns.len();
        let count = chain.columns.first().map_or(0, |c| c.spec.count);
        let mut ids: Vec<Vec<usize>> = Vec::with_capacity(n);
        for (i, c) in chain.columns.iter().enumerate() {
            let mut column = Vec::with_capacity(count + 1);
            if c.shares_base && i > 0 {
                column.push(ids[i - 1][0]);
            } else {
                column.push(nodes.len());
                nodes.push(c.base);
                growth.push(0.0);
            }
            for k in 1..=count {
                column.push(nodes.len());
                nodes.push(c.point(k, 1.0, loops, li));
                growth.push(c.spec.growth);
            }
            ids.push(column);
        }
        let pairs = if chain.closed { n } else { n.saturating_sub(1) };
        for i in 0..pairs {
            let j = (i + 1) % n;
            let shared = ids[i][0] == ids[j][0];
            for k in 0..count {
                if shared && k == 0 {
                    cells.push(vec![ids[i][0], ids[j][1], ids[i][1]]);
                } else {
                    cells.push(vec![ids[i][k], ids[j][k], ids[j][k + 1], ids[i][k + 1]]);
                }
            }
            if !shared {
                // the wall piece lies on the edge of its first column
                let (from, to) = (&chain.columns[i], &chain.columns[j]);
                boundary.push(BoundaryEdge {
                    nodes: [ids[i][0], ids[j][0]],
                    boundary: from.boundary,
                });
                // the next column stands on this edge, or at its end
                let end = if to.edge == from.edge && to.t > from.t {
                    to.t
                } else {
                    1.0
                };
                pieces.push(Piece {
                    loop_index: li,
                    edge: from.edge,
                    t: [from.t, end],
                });
            }
        }
        for (i, c) in chain.columns.iter().enumerate() {
            if let Path::Along {
                edge,
                from_start,
                stretch,
            } = c.path
            {
                let on = loops[li].edges[edge].boundary;
                let reach = (stretch * c.height(count, 1.0) / loops[li].edges[edge].curve.length())
                    .min(1.0);
                let length = loops[li].edges[edge].curve.length();
                let at = |k: usize| {
                    let t = (stretch * c.height(k, 1.0) / length).min(1.0);
                    if from_start { t } else { 1.0 - t }
                };
                for k in 0..count {
                    let (pair, t) = if from_start {
                        ([ids[i][k], ids[i][k + 1]], [at(k), at(k + 1)])
                    } else {
                        ([ids[i][k + 1], ids[i][k]], [at(k + 1), at(k)])
                    };
                    boundary.push(BoundaryEdge {
                        nodes: pair,
                        boundary: on,
                    });
                    pieces.push(Piece {
                        loop_index: li,
                        edge,
                        t,
                    });
                }
                if from_start {
                    stack_at_start.insert((li, edge), (ids[i][count], reach));
                } else {
                    stack_at_end.insert((li, edge), (ids[i][count], 1.0 - reach));
                }
            }
        }
        if !chain.closed && n > 0 {
            let edges = loops[li].edges.len();
            if matches!(chain.columns[0].path, Path::Straight { .. }) {
                side_at_end.insert((li, (chain.edges[0] + edges - 1) % edges), ids[0].clone());
            }
            if matches!(chain.columns[n - 1].path, Path::Straight { .. }) {
                side_at_start.insert((li, (chain.edges[1] + 1) % edges), ids[n - 1].clone());
            }
        }
        tops_of.insert((li, chain.edges[0]), ids.iter().map(|c| c[count]).collect());
        strips.push(Strip {
            loop_index: li,
            closed: chain.closed,
            feet: chain
                .columns
                .iter()
                .map(|c| Foot {
                    edge: c.edge,
                    t: c.t,
                    boundary: c.boundary,
                    along: matches!(c.path, Path::Along { .. }),
                })
                .collect(),
            columns: ids,
        });
        // the squeezed stretches
        let mut i = 0;
        while i < n {
            if chain.columns[i].f >= 0.98 {
                i += 1;
                continue;
            }
            let mut j = i;
            let mut least = i;
            while j < n && chain.columns[j].f < 0.98 {
                if chain.columns[j].f < chain.columns[least].f {
                    least = j;
                }
                j += 1;
            }
            let c = &chain.columns[least];
            squeezed.push(Squeezed {
                at: c.base,
                boundary: c.boundary,
                factor: c.f,
                first_height: c.f * c.spec.first,
                length: chain.columns[j - 1].s - chain.columns[i].s,
            });
            i = j;
        }
    }

    // the edges without layers, and the loops around the inside
    let mut core = Vec::new();
    for (li, l) in loops.iter().enumerate() {
        let n = l.edges.len();
        let layered: Vec<bool> = l
            .edges
            .iter()
            .map(|e| spec_of(e.boundary).is_some())
            .collect();
        if layered.iter().all(|&x| x) {
            if let Some(tops) = tops_of.get(&(li, 0)) {
                core.push(tops.clone());
            }
            continue;
        }
        // the corner nodes between two edges without layers
        let mut corner: Vec<Option<usize>> = vec![None; n];
        let mut ring: Vec<usize> = Vec::new();
        // start at an edge without layers that follows a layered one, or
        // at any edge when there are no layers
        let first = (0..n)
            .find(|&e| !layered[e] && layered[(e + n - 1) % n])
            .unwrap_or(0);
        let mut e = first;
        loop {
            if layered[e] {
                // a chain starts here: its tops but the first
                if let Some(tops) = tops_of.get(&(li, e)) {
                    ring.extend(tops.iter().skip(1));
                }
                while layered[e] {
                    e = (e + 1) % n;
                }
                if e == first {
                    break;
                }
                continue;
            }
            let curve = &l.edges[e].curve;
            let on = l.edges[e].boundary;
            let head = stack_at_start.get(&(li, e));
            let tail = stack_at_end.get(&(li, e));
            let mut node_of = |slot: usize, p: P2, nodes: &mut Vec<P2>| -> usize {
                *corner[slot].get_or_insert_with(|| {
                    nodes.push(p);
                    nodes.len() - 1
                })
            };
            // the open side of a stack that stands square on its wall
            // belongs to the loop round the inside
            let side_before = side_at_start.get(&(li, e));
            let side_after = side_at_end.get(&(li, e));
            // the foot of such a side and the height of its first layer:
            // the edge starts there with pieces of that length, so that
            // the triangles between the two are not flat
            let mut feet: Vec<(P2, f64)> = Vec::new();
            let foot = |side: &[usize], nodes: &[P2]| {
                (
                    nodes[side[0]],
                    side.get(1)
                        .map_or(f64::INFINITY, |&k| dist(nodes[side[0]], nodes[k])),
                )
            };
            let (from, t0) = match (head, side_before) {
                (Some(&(top, t)), _) => (top, t),
                (None, Some(side)) => {
                    // down from below its top, which the chain gave
                    ring.extend(side.iter().rev().skip(1));
                    feet.push(foot(side, &nodes));
                    (side[0], 0.0)
                }
                (None, None) => (node_of(e, curve.start(), &mut nodes), 0.0),
            };
            let (to, t1) = match (tail, side_after) {
                (Some(&(top, t)), _) => (top, t),
                (None, Some(side)) => {
                    feet.push(foot(side, &nodes));
                    (side[0], 1.0)
                }
                (None, None) => (node_of((e + 1) % n, curve.end(), &mut nodes), 1.0),
            };
            if t1 <= t0 {
                return Err(Refusal::new(
                    "the wall layers at the two ends of this edge meet: set thinner layers on the walls beside it",
                    Some(curve.point(0.5)),
                ));
            }
            let ts = divide_by(
                curve,
                t0,
                t1,
                |p| {
                    feet.iter().fold(field.at(p), |h, &(at, first)| {
                        h.min(first + field.rate * dist(p, at))
                    })
                },
                1,
            );
            let mut before = from;
            for (k, &t) in ts.iter().enumerate().skip(1) {
                let id = if k + 1 == ts.len() {
                    to
                } else {
                    nodes.push(curve.point(t));
                    nodes.len() - 1
                };
                boundary.push(BoundaryEdge {
                    nodes: [before, id],
                    boundary: on,
                });
                pieces.push(Piece {
                    loop_index: li,
                    edge: e,
                    t: [ts[k - 1], t],
                });
                ring.push(id);
                before = id;
            }
            if let (None, Some(side)) = (tail, side_after) {
                // up to the top, from where the chain's tops go on
                ring.extend(side.iter().skip(1));
            }
            e = (e + 1) % n;
            if e == first {
                break;
            }
        }
        core.push(ring);
    }
    growth.resize(nodes.len(), 0.0);
    Ok(Layered {
        nodes,
        cells,
        boundary,
        pieces,
        growth,
        core,
        squeezed,
        corners,
        strips,
    })
}
