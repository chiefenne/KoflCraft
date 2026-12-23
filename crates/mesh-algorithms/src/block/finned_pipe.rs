//! The finned pipe: a round pipe along z with fins that stand on its outer
//! wall, a fluid inside and another in a box around it, in blocks of
//! hexahedra (BS-03, MD-01, MD-17). One piece of a heat exchanger that
//! repeats along the pipe: its two ends are the same section.
//!
//! **Layout.** All grid lines round the pipe run from the core of the inner
//! fluid out to the box, so the section is a stack of rings round a square:
//! the inner fluid between core and wall, the pipe wall, the ring the fins
//! stand in, and the ring from the fins' tips to the box. Each fin takes a
//! few lines across its thickness, each gap between two fins the lines that
//! grow from both fins' sides. The rings are cut into blocks at the fins'
//! sides, at the lines that run to the corners of the box and of the core,
//! and, since the core is a grid, at the lines opposite to all of these
//! across it. Any number of fins of any size at any angle gives such a
//! layout; equal fins evenly spaced give the fewest blocks.
//!
//! **Shapes.** The pipe's circles are arcs, the fins' sides and tips
//! straight: a fin is a rectangle whose foot is the pipe. Between the tips
//! of two fins the ring's border is an arc, or a smooth curve from the one
//! tip to the other when the fins differ in length.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use mesh_core::block::{
    BlockSpec, BlockTopology, Curve, Distribution, EdgeEnd, EdgeSpec, PatchSpec, corner_slot,
};
use mesh_core::geometry::Vec3;

use super::distribution::fractions;
use super::templates::{Template, counts, positive};

/// One fin: the angle of its middle from +x towards +y in degrees, its
/// thickness, and its length from the pipe's outer wall to its tip.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fin {
    pub angle: f64,
    pub thickness: f64,
    pub length: f64,
}

/// The finned pipe. Lengths in metres.
#[derive(Clone, Debug, PartialEq)]
pub struct FinnedPipe {
    pub outer_diameter: f64,
    pub wall_thickness: f64,
    /// Length of the piece along the pipe (+z).
    pub length: f64,
    pub fins: Vec<Fin>,
    /// The box round the pipe, from the axis: to the inlet (−x), to the
    /// outlet (+x) and to each side (±y).
    pub upstream: f64,
    pub downstream: f64,
    pub side: f64,
    /// First cell on the walls in the outer and in the inner fluid.
    pub outer_spacing: f64,
    pub inner_spacing: f64,
    /// Ratio of neighbouring cells off the walls.
    pub growth: f64,
    /// The angle in degrees one cell in a gap takes round the pipe on
    /// average, at most: it sets the cells of a wide gap, the growth off the
    /// fins those of a narrow one.
    pub turn: f64,
    /// Cells through the pipe wall, across each fin (even) and along the
    /// pipe.
    pub wall_cells: usize,
    pub fin_cells: usize,
    pub length_cells: usize,
    /// Give every fin a domain of its own (`fin_1`, …, in the order given)
    /// beside the pipe's (`pipe`), in place of one domain `metal`.
    pub separate_fins: bool,
}

/// Domains of the fluids, and of the solid when the fins are not separate.
pub const INNER: &str = "water";
pub const OUTER: &str = "air";
pub const SOLID: &str = "metal";
/// The solid domains with separate fins: the pipe, and each fin's prefix.
pub const PIPE: &str = "pipe";
pub const FIN: &str = "fin_";

/// Corner radius of the inner fluid's core over the inner radius.
const CORE: f64 = 0.6;
/// The largest turn of one block round the pipe.
const WIDEST: f64 = PI / 4.0;
/// Lines nearer than this to a block border use the border.
const SNAP: usize = 2;
/// How far the core's sides may turn from a quarter of the circle.
const CORE_TURN: f64 = PI / 12.0;
/// Samples of the curve between two tips.
const SAMPLES: usize = 256;

/// A run of cells round the pipe: across a fin, or a gap between two.
struct Run {
    /// First grid line and number of cells.
    start: usize,
    cells: usize,
    /// Angles where it starts and ends on the pipe.
    angles: [f64; 2],
    /// Its border at the tips from start to end, sampled by length, and
    /// whether that border is one arc about the axis.
    tips: Vec<Vec3>,
    round: bool,
    /// Fractions of its grid lines on the pipe's outside and at the tips.
    foot: Vec<f64>,
    tip: Vec<f64>,
    /// The fin it crosses.
    fin: Option<usize>,
}

fn polar(r: f64, a: f64) -> Vec3 {
    Vec3::new(r * a.cos(), r * a.sin(), 0.0)
}

/// Cells of a line of length `l` that grows by `growth` from `first` at
/// one end (`ends` 1) or at both (`ends` 2).
fn grown(l: f64, first: f64, growth: f64, ends: f64) -> usize {
    let half = l / ends;
    let n = if growth > 1.0 + 1e-9 {
        (1.0 + half / first * (growth - 1.0)).ln() / growth.ln()
    } else {
        half / first
    };
    (ends * n).ceil().max(2.0) as usize
}

/// The point at fraction `s` of the length of a border sampled evenly.
fn along(p: &[Vec3], s: f64) -> Vec3 {
    let x = s.clamp(0.0, 1.0) * (p.len() - 1) as f64;
    let k = (x as usize).min(p.len() - 2);
    p[k] + (p[k + 1] - p[k]) * (x - k as f64)
}

/// The border between two tips, `SAMPLES` pieces of equal length: from `a`
/// to `b` (radius, angle) with the radius a cubic of the angle that leaves
/// both tips along the circle.
fn between_tips(a: (f64, f64), b: (f64, f64)) -> Vec<Vec3> {
    let point = |u: f64| {
        let r = a.0 + (b.0 - a.0) * u * u * (3.0 - 2.0 * u);
        polar(r, a.1 + (b.1 - a.1) * u)
    };
    let fine: Vec<Vec3> = (0..=4 * SAMPLES)
        .map(|i| point(i as f64 / (4 * SAMPLES) as f64))
        .collect();
    let mut length = vec![0.0; fine.len()];
    for i in 1..fine.len() {
        length[i] = length[i - 1] + (fine[i] - fine[i - 1]).length();
    }
    let total = length[fine.len() - 1];
    (0..=SAMPLES)
        .map(|i| {
            let l = total * i as f64 / SAMPLES as f64;
            let k = length.partition_point(|&x| x < l).clamp(1, fine.len() - 1);
            let t = (l - length[k - 1]) / (length[k] - length[k - 1]);
            point((k as f64 - 1.0 + t) / (4 * SAMPLES) as f64)
        })
        .collect()
}

/// Check the sizes; the fins in the order of their angles, each with its
/// place in the list.
fn checked(p: &FinnedPipe) -> Result<Vec<(usize, Fin)>, String> {
    for (v, what) in [
        (p.outer_diameter, "the outer diameter"),
        (p.wall_thickness, "the wall thickness"),
        (p.length, "the length"),
        (p.outer_spacing, "the first cell outside"),
        (p.inner_spacing, "the first cell inside"),
        (p.turn, "the turn of a cell"),
    ] {
        positive(v, what)?;
    }
    counts(&[p.wall_cells, p.fin_cells, p.length_cells])?;
    if p.fin_cells % 2 == 1 {
        return Err("the cells across a fin must be even".into());
    }
    if !(1.0..=2.0).contains(&p.growth) {
        return Err("the growth of the cells must be between 1 and 2".into());
    }
    let ro = 0.5 * p.outer_diameter;
    if p.wall_thickness >= 0.9 * ro {
        return Err("the wall leaves no channel: it must be thinner than 0.9 outer radii".into());
    }
    if p.fins.is_empty() {
        return Err("a finned pipe needs at least one fin".into());
    }
    let mut fins: Vec<(usize, Fin)> = p.fins.iter().copied().enumerate().collect();
    for (i, f) in &mut fins {
        let n = *i + 1;
        positive(f.thickness, &format!("the thickness of fin {n}"))?;
        positive(f.length, &format!("the length of fin {n}"))?;
        if !f.angle.is_finite() {
            return Err(format!("the angle of fin {n} must be finite"));
        }
        if f.thickness >= ro {
            return Err(format!("fin {n} is thicker than the pipe's outer radius"));
        }
        f.angle = f.angle.rem_euclid(360.0).to_radians();
        let reach = (ro + f.length).hypot(0.5 * f.thickness);
        let room = p.upstream.min(p.downstream).min(p.side);
        if room.is_nan() || room <= 1.1 * reach {
            return Err(format!(
                "fin {n} reaches {reach:.4} from the axis; the box must leave at least a tenth more on every side"
            ));
        }
    }
    fins.sort_by(|a, b| a.1.angle.total_cmp(&b.1.angle));
    for k in 0..fins.len() {
        let (i, f) = fins[k];
        let (j, g) = fins[(k + 1) % fins.len()];
        let mut gap = g.angle - f.angle;
        if k + 1 == fins.len() {
            gap += 2.0 * PI;
        }
        gap -= (0.5 * f.thickness / ro).asin() + (0.5 * g.thickness / ro).asin();
        if gap * ro <= 4.0 * p.outer_spacing {
            return Err(format!(
                "fins {} and {} leave no room between them on the pipe",
                i + 1,
                j + 1
            ));
        }
    }
    Ok(fins)
}

/// The runs round the pipe, from the first fin's first side on.
fn runs(p: &FinnedPipe, fins: &[(usize, Fin)]) -> Result<Vec<Run>, String> {
    let ro = 0.5 * p.outer_diameter;
    // half the angle a fin takes on the pipe and at its tip, and the
    // radius of its tip's corners
    let foot = |f: &Fin| (0.5 * f.thickness / ro).asin();
    let tip = |f: &Fin| (0.5 * f.thickness).atan2(ro + f.length);
    let reach = |f: &Fin| (0.5 * f.thickness).hypot(ro + f.length);
    let law = Distribution::Tanh {
        first: p.outer_spacing,
        last: p.outer_spacing,
    };
    let mut out = Vec::new();
    let mut start = 0;
    for (k, (place, f)) in fins.iter().enumerate() {
        let even: Vec<f64> = (0..=p.fin_cells)
            .map(|c| c as f64 / p.fin_cells as f64)
            .collect();
        let corners = [-1.0, 1.0].map(|s| polar(reach(f), f.angle + s * tip(f)));
        out.push(Run {
            start,
            cells: p.fin_cells,
            angles: [f.angle - foot(f), f.angle + foot(f)],
            tips: corners.to_vec(),
            round: false,
            foot: even.clone(),
            tip: even,
            fin: Some(*place),
        });
        start += p.fin_cells;
        let (_, g) = fins[(k + 1) % fins.len()];
        let next = g.angle + if k + 1 == fins.len() { 2.0 * PI } else { 0.0 };
        let angles = [f.angle + foot(f), next - foot(&g)];
        let (a, b) = ((reach(f), f.angle + tip(f)), (reach(&g), next - tip(&g)));
        let tips = between_tips(a, b);
        let at_tips: f64 = tips.windows(2).map(|w| (w[1] - w[0]).length()).sum();
        let on_pipe = ro * (angles[1] - angles[0]);
        let turned = ((angles[1] - angles[0]).to_degrees() / p.turn).ceil() as usize;
        let cells = grown(at_tips.max(on_pipe), p.outer_spacing, p.growth, 2.0)
            .max(turned)
            .next_multiple_of(2);
        out.push(Run {
            start,
            cells,
            angles,
            tips,
            round: (a.0 - b.0).abs() <= 1e-12 * a.0,
            foot: fractions(&law, cells, on_pipe)?,
            tip: fractions(&law, cells, at_tips)?,
            fin: None,
        });
        start += cells;
    }
    Ok(out)
}

/// The nearest of `cuts` within [`SNAP`] lines of `line`, or `line`.
fn snapped(cuts: &BTreeSet<usize>, line: usize, lines: usize) -> usize {
    cuts.iter()
        .copied()
        .map(|c| (c.abs_diff(line).min(lines - c.abs_diff(line)), c))
        .filter(|&(d, _)| d <= SNAP)
        .min()
        .map_or(line, |(_, c)| c)
}

/// The core's first corner and the cells of its first two sides, and the
/// cuts it needs.
type Core = ([usize; 3], BTreeSet<usize>);

/// The core's corners among `lines` grid lines whose angles on the inner
/// wall are `angle`: the first corner and the cells of its first two sides
/// (the other two repeat them), and the cuts with those the core's
/// opposite sides hand each other. The corners chosen add the fewest cuts,
/// then turn least from a square.
fn core(cuts: &BTreeSet<usize>, angle: &[f64]) -> Result<Core, String> {
    let lines = angle.len();
    let half = lines / 2;
    let mut best: Option<((usize, f64), Core)> = None;
    for a in 1..half {
        let b = half - a;
        for first in 0..lines {
            let corner = [0, a, half, half + a].map(|c| (first + c) % lines);
            let turn = (0..4)
                .map(|k| {
                    let d = angle[corner[(k + 1) % 4]] - angle[corner[k]];
                    (d.rem_euclid(2.0 * PI) - PI / 2.0).abs()
                })
                .fold(0.0f64, f64::max);
            if turn > CORE_TURN {
                continue;
            }
            // line `first + q` faces line `first + a + half + a - q` …
            // across the core, side by side
            let mut all = cuts.clone();
            all.extend(corner);
            for &c in cuts {
                let q = (c + lines - first) % lines;
                let side = |from: usize, n: usize| (q >= from && q <= from + n).then(|| q - from);
                if let Some(s) = side(0, a) {
                    all.insert((first + half + a - s) % lines);
                }
                if let Some(s) = side(half, a) {
                    all.insert((first + a - s) % lines);
                }
                if let Some(s) = side(a, b) {
                    all.insert((first + lines - s) % lines);
                }
                if let Some(s) = side(half + a, b) {
                    all.insert((first + a + b - s) % lines);
                }
            }
            let score = (all.len(), turn);
            if best
                .as_ref()
                .is_none_or(|(s, _)| score.0 < s.0 || (score.0 == s.0 && score.1 < s.1 - 1e-12))
            {
                best = Some((score, ([first, a, b], all)));
            }
        }
    }
    best.map(|(_, core)| core).ok_or_else(|| {
        "the fins leave no square core for the inner fluid: more cells round the pipe are needed"
            .into()
    })
}

/// Collects vertices, edges, blocks and patches; every section entity
/// stands on both ends of the piece.
struct Builder {
    length: f64,
    length_cells: usize,
    vertices: Vec<Vec3>,
    edges: Vec<EdgeSpec>,
    blocks: Vec<BlockSpec>,
    patches: Vec<PatchSpec>,
}

impl Builder {
    /// A point of the section: the vertex at z = 0; the one at the other
    /// end follows it.
    fn vertex(&mut self, p: Vec3) -> usize {
        self.vertices.push(p);
        self.vertices.push(Vec3::new(p.x, p.y, self.length));
        self.vertices.len() - 2
    }

    fn edge(&mut self, a: usize, b: usize, curve: &Curve, distribution: &Distribution) {
        for k in 0..2 {
            let up = |p: &Vec3| Vec3::new(p.x, p.y, k as f64 * self.length);
            self.edges.push(EdgeSpec {
                vertices: [a + k, b + k],
                curve: match curve {
                    Curve::Line => Curve::Line,
                    Curve::Arc { through } => Curve::Arc {
                        through: up(through),
                    },
                    Curve::Spline { through } => Curve::Spline {
                        through: through.iter().map(up).collect(),
                    },
                },
                distribution: distribution.clone(),
            });
        }
    }

    fn face(&mut self, patch: &str, face: [usize; 4]) {
        match self.patches.iter_mut().find(|p| p.name == patch) {
            Some(p) => p.faces.push(face),
            None => self.patches.push(PatchSpec {
                name: patch.into(),
                faces: vec![face],
            }),
        }
    }

    /// The block over a section quad (counter-clockwise from its corner
    /// 00: 10, 11, 01), its ends in the pair of patches of `ends`.
    fn block(&mut self, q: [usize; 4], cells: [usize; 2], domain: &str, ends: &str) {
        let mut vertices = [0; 8];
        for k in 0..2 {
            for (c, (i, j)) in [(0, 0), (1, 0), (1, 1), (0, 1)].into_iter().enumerate() {
                vertices[corner_slot(i, j, k)] = q[c] + k;
            }
            self.face(&format!("{ends}_z{k}"), q.map(|v| v + k));
        }
        self.blocks.push(BlockSpec {
            vertices,
            cells: [cells[0], cells[1], self.length_cells],
            domain: domain.into(),
        });
    }
}

/// The blocks of a finned pipe. The patches are `air_inlet` (−x),
/// `air_outlet` (+x), `air_side_y0` and `air_side_y1`, and the two ends of
/// each material, `water_z0` and `water_z1` and so on: pairs that repeat by
/// the piece's length along +z.
pub fn finned_pipe(p: &FinnedPipe) -> Result<Template, String> {
    let fins = checked(p)?;
    let runs = runs(p, &fins)?;
    let lines: usize = runs.iter().map(|r| r.cells).sum();
    let ro = 0.5 * p.outer_diameter;
    let ri = ro - p.wall_thickness;
    let run_of = |line: usize| {
        let k = runs.partition_point(|r| r.start <= line) - 1;
        (&runs[k], line - runs[k].start)
    };
    let turn = |r: &Run, f: f64| r.angles[0] + (r.angles[1] - r.angles[0]) * f;
    // the angles of the grid lines on the inner wall (even in each run) and
    // on the outer one
    let inner: Vec<f64> = (0..lines)
        .map(|l| {
            let (r, c) = run_of(l);
            turn(r, c as f64 / r.cells as f64)
        })
        .collect();
    let outer = |l: usize| {
        let (r, c) = run_of(l);
        turn(r, r.foot[c])
    };
    let tip = |l: usize| {
        let (r, c) = run_of(l);
        along(&r.tips, r.tip[c])
    };

    // cuts: the fins' sides, the box's corners, blocks of an eighth at
    // most, then the core's corners and what faces each cut across the core
    let mut cuts: BTreeSet<usize> = runs.iter().map(|r| r.start).collect();
    let corners = [
        (p.downstream, p.side),
        (-p.upstream, p.side),
        (-p.upstream, -p.side),
        (p.downstream, -p.side),
    ];
    let mut corner_line = [0; 4];
    for (k, (x, y)) in corners.into_iter().enumerate() {
        let a = y.atan2(x);
        let off = |l: usize| {
            let t = tip(l);
            let d = (t.y.atan2(t.x) - a).rem_euclid(2.0 * PI);
            d.min(2.0 * PI - d)
        };
        let line = (0..lines)
            .min_by(|&l, &m| off(l).total_cmp(&off(m)))
            .unwrap_or(0);
        corner_line[k] = snapped(&cuts, line, lines);
    }
    if (0..4).any(|k| corner_line[k] == corner_line[(k + 1) % 4]) {
        return Err("two corners of the box fall on one grid line; widen the box".into());
    }
    cuts.extend(corner_line);
    let all: Vec<usize> = cuts.iter().copied().collect();
    for (k, &a) in all.iter().enumerate() {
        let b = all.get(k + 1).copied().unwrap_or(lines);
        let (r, c) = run_of(a);
        let wide = turn(r, (c + b - a) as f64 / r.cells as f64) - inner[a];
        let parts = (wide / WIDEST - 1e-9).ceil().max(1.0) as usize;
        cuts.extend((1..parts).map(|q| a + q * (b - a) / parts));
    }
    let ([first, a, b], cuts) = core(&cuts, &inner)?;
    let cuts: Vec<usize> = cuts.into_iter().collect();
    let n = cuts.len();
    let end = |k: usize| cuts.get(k + 1).copied().unwrap_or(lines);

    // where the grid lines meet the box: even along each side
    let on_box = |l: usize| {
        let ahead = |from: usize, to: usize| (to + lines - from) % lines;
        let k = (0..4)
            .min_by_key(|&k| ahead(corner_line[k], l))
            .unwrap_or(0);
        let (from, to) = (corner_line[k], corner_line[(k + 1) % 4]);
        let s = ahead(from, l) as f64 / ahead(from, to) as f64;
        let ((x0, y0), (x1, y1)) = (corners[k], corners[(k + 1) % 4]);
        (Vec3::new(x0 + (x1 - x0) * s, y0 + (y1 - y0) * s, 0.0), k)
    };
    // the core: a grid between its four corners; (u, v) of a line on its
    // border in cells from the first corner, u along the first side
    let core_corner =
        [0, a, a + b, 2 * a + b].map(|c| polar(CORE * ri, inner[(first + c) % lines]));
    let in_core = |u: usize, v: usize| {
        let (s, t) = (u as f64 / a as f64, v as f64 / b as f64);
        (core_corner[0] * (1.0 - s) + core_corner[1] * s) * (1.0 - t)
            + (core_corner[3] * (1.0 - s) + core_corner[2] * s) * t
    };
    let border = |l: usize| {
        let q = (l + lines - first) % lines;
        if q <= a {
            (q, 0)
        } else if q <= a + b {
            (a, q - a)
        } else if q <= 2 * a + b {
            (2 * a + b - q, b)
        } else {
            (0, 2 * a + 2 * b - q)
        }
    };

    let mut t = Builder {
        length: p.length,
        length_cells: p.length_cells,
        vertices: Vec::new(),
        edges: Vec::new(),
        blocks: Vec::new(),
        patches: Vec::new(),
    };
    // the core's vertices at the cuts of its first two sides
    let side = |second: bool| -> Vec<usize> {
        let mut s: Vec<usize> = cuts
            .iter()
            .map(|&l| border(l))
            .filter(|&(u, v)| if second { u == a } else { v == 0 })
            .map(|(u, v)| if second { v } else { u })
            .collect();
        s.sort_unstable();
        s
    };
    let (us, vs) = (side(false), side(true));
    let grid: Vec<Vec<usize>> = vs
        .iter()
        .map(|&v| us.iter().map(|&u| t.vertex(in_core(u, v))).collect())
        .collect();
    // the rings' vertices at the cuts
    let mut rings: Vec<[usize; 5]> = Vec::with_capacity(n);
    for &l in &cuts {
        let (u, v) = border(l);
        let (Ok(i), Ok(j)) = (us.binary_search(&u), vs.binary_search(&v)) else {
            return Err("a cut of the rings does not meet the core's grid".into());
        };
        rings.push([
            grid[j][i],
            t.vertex(polar(ri, inner[l])),
            t.vertex(polar(ro, outer(l))),
            t.vertex(tip(l)),
            t.vertex(on_box(l).0),
        ]);
    }

    // cells along the lines out from the core
    let around = (2.0 * PI * ri / lines as f64).min(2.0 * CORE * ri / a.max(b) as f64);
    let water = Distribution::Growth {
        first: None,
        first_ratio: 1.0,
        last: Some(p.inner_spacing),
        last_ratio: p.growth,
        largest: Some((1.5 * around).max(p.inner_spacing)),
    };
    let depth = ri * (1.0 - CORE * 0.5f64.sqrt());
    let largest = (1.5 * around).max(p.inner_spacing);
    let rising = grown(largest, p.inner_spacing * p.growth, p.growth, 1.0) as f64;
    let water_cells = (rising + (depth / largest - 0.5 * rising).max(0.0)).ceil() as usize + 2;
    let longest = p.fins.iter().map(|f| f.length).fold(0.0f64, f64::max);
    let fin_ring = grown(longest, p.outer_spacing, p.growth, 2.0);
    let far = p.upstream.max(p.downstream).max(p.side) - ro - longest;
    let outside = grown(far, p.outer_spacing, p.growth, 1.0);
    let radial = [water_cells, p.wall_cells, fin_ring, outside];
    let both = Distribution::Tanh {
        first: p.outer_spacing,
        last: p.outer_spacing,
    };
    let off_wall = Distribution::Geometric {
        spacing: p.outer_spacing,
        at: EdgeEnd::Start,
    };

    for k in 0..n {
        let (here, next) = (rings[k], rings[(k + 1) % n]);
        let (from, to) = (cuts[k], end(k));
        let (run, c) = run_of(from);
        let (c0, c1) = (c, c + to - from);
        t.edge(here[0], here[1], &Curve::Line, &water);
        t.edge(here[2], here[3], &Curve::Line, &both);
        t.edge(here[3], here[4], &Curve::Line, &off_wall);
        // the four borders round the pipe
        let part = |f: &[f64]| Distribution::Tabulated {
            fractions: f[c0..=c1]
                .iter()
                .map(|s| ((s - f[c0]) / (f[c1] - f[c0])).clamp(0.0, 1.0))
                .collect(),
        };
        let even = |c: usize| c as f64 / run.cells as f64;
        let arc = |r: f64, f0: f64, f1: f64| Curve::Arc {
            through: polar(r, turn(run, 0.5 * (f0 + f1))),
        };
        t.edge(
            here[1],
            next[1],
            &arc(ri, even(c0), even(c1)),
            &Distribution::Uniform,
        );
        t.edge(
            here[2],
            next[2],
            &arc(ro, run.foot[c0], run.foot[c1]),
            &part(&run.foot),
        );
        let (s0, s1) = (run.tip[c0], run.tip[c1]);
        let at_tips = if run.fin.is_some() {
            Curve::Line
        } else if run.round {
            Curve::Arc {
                through: along(&run.tips, 0.5 * (s0 + s1)),
            }
        } else {
            Curve::Spline {
                through: (1..8)
                    .map(|q| along(&run.tips, s0 + (s1 - s0) * q as f64 / 8.0))
                    .collect(),
            }
        };
        t.edge(here[3], next[3], &at_tips, &part(&run.tip));

        let round = to - from;
        let (pipe, fin) = match run.fin {
            Some(i) if p.separate_fins => (PIPE.to_string(), format!("{FIN}{}", i + 1)),
            Some(_) => (SOLID.into(), SOLID.into()),
            None if p.separate_fins => (PIPE.into(), OUTER.into()),
            None => (SOLID.into(), OUTER.into()),
        };
        let in_ring = if run.fin.is_some() { SOLID } else { OUTER };
        for (ring, domain, ends) in [
            (0, INNER, INNER),
            (1, pipe.as_str(), SOLID),
            (2, fin.as_str(), in_ring),
            (3, OUTER, OUTER),
        ] {
            let q = [here[ring], here[ring + 1], next[ring + 1], next[ring]];
            t.block(q, [radial[ring], round], domain, ends);
        }
        let patch = ["air_side_y1", "air_inlet", "air_side_y0", "air_outlet"][on_box(from).1];
        t.face(patch, [here[4], next[4], next[4] + 1, here[4] + 1]);
    }
    for j in 0..vs.len() - 1 {
        for i in 0..us.len() - 1 {
            let q = [
                grid[j][i],
                grid[j][i + 1],
                grid[j + 1][i + 1],
                grid[j + 1][i],
            ];
            let cells = [us[i + 1] - us[i], vs[j + 1] - vs[j]];
            t.block(q, cells, INNER, INNER);
        }
    }
    Ok(Template {
        topology: BlockTopology {
            vertices: t.vertices,
            edges: t.edges,
            blocks: t.blocks,
            patches: t.patches,
            ..BlockTopology::default()
        },
        analytic_volume: (p.upstream + p.downstream) * 2.0 * p.side * p.length,
        layout: None,
        unoptimised: None,
    })
}

/// The area of a fin's section: a rectangle whose foot is the pipe.
pub fn fin_section(outer_radius: f64, fin: &Fin) -> f64 {
    let (r, h) = (outer_radius, 0.5 * fin.thickness);
    2.0 * h * (r + fin.length) - (h * (r * r - h * h).sqrt() + r * r * (h / r).asin())
}

#[cfg(test)]
mod tests {
    use super::super::{build, check};
    use super::*;

    fn pipe(fins: Vec<Fin>) -> FinnedPipe {
        FinnedPipe {
            outer_diameter: 0.02,
            wall_thickness: 0.002,
            length: 0.06,
            fins,
            upstream: 0.10,
            downstream: 0.15,
            side: 0.10,
            outer_spacing: 4e-4,
            inner_spacing: 2e-4,
            growth: 1.3,
            turn: 3.0,
            wall_cells: 3,
            fin_cells: 4,
            length_cells: 2,
            separate_fins: false,
        }
    }

    fn star(n: usize, first: f64) -> Vec<Fin> {
        (0..n)
            .map(|k| Fin {
                angle: first + 360.0 * k as f64 / n as f64,
                thickness: 0.001,
                length: 0.02,
            })
            .collect()
    }

    /// The volume of every domain of the TFI grid.
    fn volumes(t: &BlockTopology) -> (std::collections::HashMap<String, f64>, f64) {
        let g = build(t).unwrap();
        let v = g.volumes();
        let mut out = std::collections::HashMap::new();
        for r in &g.blocks {
            let count: usize = r.cells.iter().product();
            *out.entry(r.domain.clone()).or_insert(0.0) +=
                v[r.first_cell..r.first_cell + count].iter().sum::<f64>();
        }
        let q = g
            .quality()
            .iter()
            .map(|q| q.min_scaled_jacobian)
            .fold(f64::INFINITY, f64::min);
        (out, q)
    }

    /// Invariant (BS-03, MD-14): fins of any number, size and angle give a
    /// topology that checks, without a folded cell, whose metal is the
    /// pipe and the fins within the chords of the pipe's circles, and whose
    /// two fluids are the rest. A fin on the wrong side of its angle, a tip
    /// at the wrong radius or a block given to the wrong material changes a
    /// volume; the check of the topology alone sees none of them.
    #[test]
    fn any_set_of_fins_is_blocked_with_the_right_volumes() {
        let uneven: Vec<Fin> = [
            (3.0, 1.0, 20.0),
            (50.0, 0.6, 8.0),
            (80.0, 2.0, 14.0),
            (140.0, 1.0, 30.0),
            (200.0, 1.5, 5.0),
            (300.0, 1.0, 25.0),
        ]
        .map(|(angle, thickness, length)| Fin {
            angle,
            thickness: thickness * 1e-3,
            length: length * 1e-3,
        })
        .to_vec();
        for (name, fins) in [
            ("eight, one facing the air", star(8, 0.0)),
            ("eight, turned", star(8, 22.5)),
            ("five", star(5, 10.0)),
            ("two", star(2, 90.0)),
            ("one", star(1, 180.0)),
            ("uneven", uneven),
        ] {
            let p = pipe(fins);
            let t = finned_pipe(&p)
                .unwrap_or_else(|e| panic!("{name}: {e}"))
                .topology;
            check(&t).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let (v, quality) = volumes(&t);
            let (ro, ri) = (0.010, 0.008);
            let fins: f64 = p.fins.iter().map(|f| fin_section(ro, f)).sum();
            let metal = (PI * (ro * ro - ri * ri) + fins) * p.length;
            let water = PI * ri * ri * p.length;
            let whole = 0.25 * 0.20 * p.length;
            println!("{name}: {} blocks, quality {quality:.3}", t.blocks.len());
            assert!(
                (v[SOLID] / metal - 1.0).abs() < 2e-3,
                "{name}: {v:?} {metal}"
            );
            assert!(
                (v[INNER] / water - 1.0).abs() < 2e-3,
                "{name}: {v:?} {water}"
            );
            let sum: f64 = v.values().sum();
            assert!((sum / whole - 1.0).abs() < 1e-9, "{name}: {sum} {whole}");
            assert!(quality > 0.25, "{name}: {quality}");
        }
    }

    /// Invariant: separate fins get a domain each, numbered as they are
    /// given, not in the order round the pipe.
    #[test]
    fn separate_fins_keep_their_numbers() {
        let mut p = pipe(star(3, 0.0));
        p.fins.swap(0, 2);
        p.fins[1].length = 0.01;
        p.separate_fins = true;
        let (v, _) = volumes(&finned_pipe(&p).unwrap().topology);
        assert_eq!(v.len(), 6, "{v:?}");
        for (i, f) in p.fins.iter().enumerate() {
            let exact = fin_section(0.010, f) * p.length;
            let got = v[&format!("{FIN}{}", i + 1)];
            assert!((got / exact - 1.0).abs() < 2e-3, "{i}: {got} {exact}");
        }
    }

    /// Invariant: what cannot be built is refused with the fin or the size
    /// it is about.
    #[test]
    fn impossible_pipes_are_refused() {
        let refuse = |change: &dyn Fn(&mut FinnedPipe), why: &str| {
            let mut p = pipe(star(8, 0.0));
            change(&mut p);
            let e = finned_pipe(&p).err().unwrap_or_default();
            assert!(e.contains(why), "{why}: {e}");
        };
        refuse(&|p| p.fins.clear(), "at least one fin");
        refuse(&|p| p.fins[2].angle = 47.0, "leave no room");
        refuse(&|p| p.fins[3].length = 0.095, "fin 4 reaches");
        refuse(&|p| p.wall_thickness = 0.0095, "no channel");
        refuse(&|p| p.fin_cells = 3, "even");
        refuse(&|p| p.fins[0].thickness = 0.0, "thickness of fin 1");
        refuse(&|p| p.side = f64::NAN, "box");
    }
}
