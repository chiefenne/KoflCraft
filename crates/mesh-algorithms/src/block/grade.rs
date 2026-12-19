//! Cells along a line graded towards finer cells beside it (BS-24).
//!
//! The revolved stretch of a part with openings is blocked from its
//! meridional section, whose cells along the axis are about as long as the
//! section is wide, while the pipes joined to it at its cuts have cells
//! several times shorter along the axis (design note, step 1b, part 17).
//! Its block edges along the axis then take one size along the axis,
//!
//! ```text
//! h(x) = min over the sources i of  h_i + (g - 1) dist(x, S_i)
//! ```
//!
//! over two kinds of source: the cells beside a point of the axis (a cut:
//! the mean length along the axis of the pipe's first cells there), and
//! every edge's own cells (the stretch of the axis the edge spans, and its
//! length along the axis over its count). This is gradient limiting in
//! closed form (P.-O. Persson, "Mesh size functions for implicit
//! geometries and PDE-based gradient limiting", Engineering with
//! Computers 22, 2006), the form the size field of GRD-05 takes: h grows
//! by at most g - 1 per unit of length, so a cell is at most about g times
//! as long as the one before it, and no cell is longer than the edge's own
//! cells were. Each sheet of block edges along the axis takes the count
//! the size asks on its edges (the largest, rounded to the nearest whole
//! count, never fewer than it had), and each of its edges a two-sided law
//! whose end cells are h at its ends, scaled by the one factor that makes
//! the edge hold that count. Rounding to the nearest count keeps that
//! factor within about 2/3 and 3/2 from two cells up; rounding up would
//! halve the cells of an edge that asks for a little more than one. An
//! edge that keeps one cell keeps its law.
//!
//! [`from_line`] grades the same way across the line, with the distance
//! from it in place of the place along it (design note, step 1b, part 18):
//! the stretch's section is blocked with thin cells round the pipe's
//! radius and a ring outside it one cell across, about six times as thick.
//! There the sources are the own cells of every edge of the blocks that
//! runs away from the line, the edges of sheets that leave the blocks
//! included (they are not graded, but they size the sheets beside them),
//! and the size grows outwards from the thinnest. No code was read.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::ops::Range;

use mesh_core::block::{BlockTopology, Curve, Distribution, EdgeEnd, EdgeSpec};
use mesh_core::geometry::Vec3;

use super::counts::sheets;
use super::distribution::{Evaluator, fractions};
use super::{edge_key, edge_slots};

/// The cells beside a point of the line: where along the line it lies, and
/// how long the cells there are along the line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Beside {
    pub at: f64,
    pub length: f64,
}

/// What the grading did.
#[derive(Clone, Debug, PartialEq)]
pub struct Graded {
    /// The counts of every block.
    pub cells: Vec<[usize; 3]>,
    /// The laws of the edges it changed, each on its two vertices in the
    /// order of the topology's edge list (the block's slot order for an
    /// edge the list does not have).
    pub laws: Vec<([usize; 2], Distribution)>,
    /// The sheets along the line it graded, and how many of them it gave
    /// more cells.
    pub sheets: usize,
    pub raised: usize,
}

/// The most cells the size may ask for along one edge: a sheet that asks
/// for more refuses the grading.
const MOST_CELLS: f64 = 1e5;

/// A block edge as the grid builds it: its vertices in the order of its
/// law, its law, its length and where its ends lie along the line.
struct Edge {
    from: usize,
    to: usize,
    law: Distribution,
    length: f64,
    x: [f64; 2],
}

/// A sheet along the line: its block axes (block, axis), the keys of its
/// edges and its count.
type AlongSheet = (Vec<(usize, usize)>, Vec<(usize, usize)>, usize);

fn edges_by_key(t: &BlockTopology) -> HashMap<(usize, usize), &EdgeSpec> {
    t.edges
        .iter()
        .map(|e| (edge_key(e.vertices[0], e.vertices[1]), e))
        .collect()
}

fn edge(
    t: &BlockTopology,
    specs: &HashMap<(usize, usize), &EdgeSpec>,
    a: usize,
    b: usize,
    along: &dyn Fn(usize) -> f64,
) -> Result<Edge, String> {
    let (from, to, curve, law) = match specs.get(&edge_key(a, b)) {
        Some(s) => (
            s.vertices[0],
            s.vertices[1],
            s.curve.clone(),
            s.distribution.clone(),
        ),
        None => (a, b, Curve::Line, Distribution::Uniform),
    };
    let (Some(&p), Some(&q)) = (t.vertices.get(from), t.vertices.get(to)) else {
        return Err(format!("the edge {from}–{to} names a missing vertex"));
    };
    let length = Evaluator::new(p, q, &curve)?.length();
    if !(length.is_finite() && length > 0.0) {
        return Err(format!("the edge {from}–{to} has no length"));
    }
    Ok(Edge {
        from,
        to,
        law,
        length,
        x: [along(from), along(to)],
    })
}

/// The law of an edge of `n` cells whose end cells are `a` and `z`: two-
/// sided from three cells up, else (or where the ends would fill most of
/// the edge) one-sided at the shorter end.
fn law(a: f64, z: f64, length: f64, n: usize) -> Distribution {
    if n == 1 {
        Distribution::Uniform
    } else if n >= 3 && a + z < 0.9 * length {
        Distribution::Tanh { first: a, last: z }
    } else if a <= z {
        Distribution::Geometric {
            spacing: a,
            at: EdgeEnd::Start,
        }
    } else {
        Distribution::Geometric {
            spacing: z,
            at: EdgeEnd::End,
        }
    }
}

/// Grade the cells along the line `origin + s direction` of the block
/// edges of `blocks` (module documentation): the sheets of block edges
/// within 60° of the line on average whose blocks all lie in `blocks` take
/// the size that grows from the cells `beside` the line and from their own
/// cells by at most `growth` per cell. Other sheets keep their counts and
/// laws. A law that the edge already has (a wall spacing) keeps its end
/// cells where they are the shorter. A graded law that an edge cannot hold
/// refuses the grading, as do a line without a direction, a growth of 1 or
/// less and blocks beyond the topology.
pub fn along_line(
    t: &BlockTopology,
    blocks: Range<usize>,
    origin: Vec3,
    direction: Vec3,
    beside: &[Beside],
    growth: f64,
) -> Result<Graded, String> {
    let d = unit(direction)?;
    if beside
        .iter()
        .any(|b| !(b.at.is_finite() && b.length.is_finite() && b.length > 0.0))
    {
        return Err("the cells beside the line need a place and a positive length".into());
    }
    grade(t, blocks, &|p| (p - origin).dot(d), beside, growth)
}

/// Grade the cells across the line `origin + s direction`, by their
/// distance from it, as [`along_line`] grades them along it: the sheets of
/// block edges whose edges run away from the line (within 60° of its
/// radius on average) and whose blocks all lie in `blocks` take the size
/// that grows from the own cells of every such edge of `blocks` by at most
/// `growth` per cell. In a part of revolution about the line, a ring of
/// blocks one cell across beside finer cells nearer the axis takes cells
/// that grow from those (design note, step 1b, part 18).
pub fn from_line(
    t: &BlockTopology,
    blocks: Range<usize>,
    origin: Vec3,
    direction: Vec3,
    growth: f64,
) -> Result<Graded, String> {
    let d = unit(direction)?;
    grade(
        t,
        blocks,
        &|p| {
            let q = p - origin;
            (q - d * q.dot(d)).length()
        },
        &[],
        growth,
    )
}

fn unit(direction: Vec3) -> Result<Vec3, String> {
    let l = direction.length();
    if !(l.is_finite() && l > 0.0) {
        return Err("the line needs a direction".into());
    }
    Ok(direction / l)
}

/// The grading of [`along_line`] and [`from_line`] by the place `place`
/// gives a point (its coordinate along the line, or its distance from it).
fn grade(
    t: &BlockTopology,
    blocks: Range<usize>,
    place: &dyn Fn(Vec3) -> f64,
    beside: &[Beside],
    growth: f64,
) -> Result<Graded, String> {
    if !(growth.is_finite() && growth > 1.0) {
        return Err("the growth must be finite and greater than 1".into());
    }
    let nb = t.blocks.len();
    if blocks.end > nb {
        return Err(format!(
            "the blocks {}..{} are not all in the topology ({nb})",
            blocks.start, blocks.end
        ));
    }
    let along = |v: usize| place(t.vertices[v]);
    let specs = edges_by_key(t);
    let sheet = sheets(t);
    let mut members: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (id, &s) in sheet.iter().enumerate() {
        members.entry(s).or_default().push((id / 3, id % 3));
    }
    let mut edges: BTreeMap<(usize, usize), Edge> = BTreeMap::new();
    // the sheets along the line inside `blocks`: their members, edges and
    // count
    let mut along_sheets: Vec<AlongSheet> = Vec::new();
    for mem in members.values() {
        if mem.iter().any(|&(b, _)| !blocks.contains(&b)) {
            continue;
        }
        let mut keys = Vec::new();
        let mut is_along = true;
        for &(b, axis) in mem {
            let v = t.blocks[b].vertices;
            let mut cos = 0.0;
            for (ax, s, e) in edge_slots() {
                if ax != axis {
                    continue;
                }
                let key = edge_key(v[s], v[e]);
                if let Entry::Vacant(slot) = edges.entry(key) {
                    slot.insert(edge(t, &specs, v[s], v[e], &along)?);
                }
                let x = edges[&key].x;
                cos += (x[1] - x[0]).abs() / edges[&key].length;
                keys.push(key);
            }
            if cos < 2.0 {
                is_along = false;
            }
        }
        if !is_along {
            continue;
        }
        keys.sort_unstable();
        keys.dedup();
        let count = mem
            .iter()
            .map(|&(b, axis)| t.blocks[b].cells[axis])
            .max()
            .unwrap_or(1);
        along_sheets.push((mem.clone(), keys, count));
    }
    // the sources: the cells beside the line, and the own cells of every
    // edge of `blocks` within 60° of the line (or of its radius), those of
    // the graded sheets and of sheets that run out of `blocks` alike: the
    // cells of a sheet that runs out still size the sheets beside it (an
    // edge has one count in all its blocks, so each counts once)
    let mut sources: Vec<(f64, f64, f64)> = beside.iter().map(|b| (b.at, b.at, b.length)).collect();
    let mut own: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for b in blocks.clone() {
        let block = &t.blocks[b];
        for (axis, s, e) in edge_slots() {
            let (p, q) = (block.vertices[s], block.vertices[e]);
            let key = edge_key(p, q);
            if let Entry::Vacant(slot) = edges.entry(key) {
                slot.insert(edge(t, &specs, p, q, &along)?);
            }
            let x = edges[&key].x;
            if (x[1] - x[0]).abs() >= 0.5 * edges[&key].length {
                own.insert(key, block.cells[axis]);
            }
        }
    }
    for (key, count) in &own {
        let x = edges[key].x;
        let (lo, hi) = (x[0].min(x[1]), x[0].max(x[1]));
        if hi > lo {
            sources.push((lo, hi, (hi - lo) / *count as f64));
        }
    }
    let rate = growth - 1.0;
    let size = |x: f64| {
        sources
            .iter()
            .map(|&(lo, hi, h)| h + rate * (lo - x).max(x - hi).max(0.0))
            .fold(f64::INFINITY, f64::min)
    };
    // the cells the size asks for between two places of the line
    // (Simpson's rule; the size is piecewise linear)
    let cells_between = |x0: f64, x1: f64| {
        const STEPS: usize = 128;
        let h = (x1 - x0).abs() / STEPS as f64;
        let at = |k: f64| x0 + (x1 - x0) * k / STEPS as f64;
        (0..STEPS)
            .map(|k| {
                let k = k as f64;
                h * (1.0 / size(at(k)) + 4.0 / size(at(k + 0.5)) + 1.0 / size(at(k + 1.0))) / 6.0
            })
            .sum::<f64>()
    };
    let mut cells: Vec<[usize; 3]> = t.blocks.iter().map(|b| b.cells).collect();
    let mut laws = Vec::new();
    let mut raised = 0;
    for (mem, keys, count) in &along_sheets {
        let asked: Vec<f64> = keys
            .iter()
            .map(|k| cells_between(edges[k].x[0], edges[k].x[1]))
            .collect();
        let most = asked.iter().copied().fold(0.0, f64::max);
        // a source far finer than the steps of the sum can ask for more
        // cells than any grid holds: refused, not allocated
        if most.is_nan() || most > MOST_CELLS {
            return Err(format!(
                "the size along the line asks for more than {MOST_CELLS:.0} cells on one edge"
            ));
        }
        let n = (*count).max(most.round().max(1.0) as usize);
        if n > *count {
            raised += 1;
        }
        for &(b, axis) in mem {
            cells[b][axis] = n;
        }
        for (key, &wanted) in keys.iter().zip(&asked) {
            let e = &edges[key];
            let dx = (e.x[1] - e.x[0]).abs();
            // the end cells along the edge, scaled so that it holds n
            let scale = wanted / n as f64 * e.length / dx;
            let (mut a, mut z) = (scale * size(e.x[0]), scale * size(e.x[1]));
            let own = e.length / n as f64;
            // one cell has no law to grade, and a wall spacing stays
            if n == 1 {
                continue;
            }
            if n == *count && (a - own).abs() <= 1e-6 * own && (z - own).abs() <= 1e-6 * own {
                continue;
            }
            match e.law {
                Distribution::Uniform | Distribution::Tabulated { .. } => {}
                Distribution::Growth { first, last, .. } => {
                    if let Some(h) = first {
                        a = a.min(h);
                    }
                    if let Some(h) = last {
                        z = z.min(h);
                    }
                }
                Distribution::Geometric {
                    spacing,
                    at: EdgeEnd::Start,
                } => a = a.min(spacing),
                Distribution::Geometric {
                    spacing,
                    at: EdgeEnd::End,
                } => z = z.min(spacing),
                Distribution::Tanh { first, last } => {
                    a = a.min(first);
                    z = z.min(last);
                }
            }
            let graded = law(a, z, e.length, n);
            // a law the edge cannot hold refuses the grading: the grid
            // would fail on it, so the caller keeps the cells it had
            fractions(&graded, n, e.length).map_err(|why| {
                format!(
                    "the edge {}–{} cannot hold {n} cells graded from {a:.3e} to {z:.3e}: {why}",
                    e.from, e.to
                )
            })?;
            laws.push(([e.from, e.to], graded));
        }
    }
    Ok(Graded {
        cells,
        laws,
        sheets: along_sheets.len(),
        raised,
    })
}

/// The first cells, measured along the line, of the block edges of
/// `blocks` that leave the vertices `at` within 60° of the line, as their
/// counts and laws make them: the cells beside a cut for
/// [`along_line`].
pub fn cells_beside(
    t: &BlockTopology,
    blocks: Range<usize>,
    at: &[usize],
    origin: Vec3,
    direction: Vec3,
) -> Result<Vec<f64>, String> {
    let l = direction.length();
    if !(l.is_finite() && l > 0.0) {
        return Err("the line needs a direction".into());
    }
    let d = direction / l;
    let along = |v: usize| (t.vertices[v] - origin).dot(d);
    let specs = edges_by_key(t);
    let mut seen = std::collections::BTreeSet::new();
    let mut out = Vec::new();
    for b in blocks {
        let Some(block) = t.blocks.get(b) else {
            return Err(format!("block {b} is not in the topology"));
        };
        for (axis, s, e) in edge_slots() {
            let (p, q) = (block.vertices[s], block.vertices[e]);
            if at.contains(&p) == at.contains(&q) || !seen.insert(edge_key(p, q)) {
                continue;
            }
            let edge = edge(t, &specs, p, q, &along)?;
            let dx = (edge.x[1] - edge.x[0]).abs();
            if dx < 0.5 * edge.length {
                continue;
            }
            let n = block.cells[axis];
            let f = fractions(&edge.law, n, edge.length)?;
            let first = if at.contains(&edge.from) {
                f[1]
            } else {
                1.0 - f[n - 1]
            };
            out.push(first * dx);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_core::block::BlockSpec;

    /// Unit boxes in y and z, side by side along x between the places
    /// `x`, with `counts` cells along x and one across.
    fn row(x: &[f64], counts: &[usize]) -> BlockTopology {
        let mut vertices = Vec::new();
        for &xi in x {
            for (y, z) in [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)] {
                vertices.push(Vec3::new(xi, y, z));
            }
        }
        // the corners at place i: (y, z) = 00, 01, 10, 11 at 4 i + 0..4
        let blocks = counts
            .iter()
            .enumerate()
            .map(|(i, &n)| {
                let (a, b) = (4 * i, 4 * i + 4);
                BlockSpec {
                    // slot order: (0,0,0), (1,0,0), (1,1,0), (0,1,0) and
                    // the same at k = 1, with i along x, j along y, k
                    // along z
                    vertices: [a, b, b + 2, a + 2, a + 1, b + 1, b + 3, a + 3],
                    cells: [n, 1, 1],
                    domain: "fluid".into(),
                }
            })
            .collect();
        BlockTopology {
            vertices,
            blocks,
            ..Default::default()
        }
    }

    /// The topology with the grading's counts and laws.
    fn graded(t: &BlockTopology, g: &Graded) -> BlockTopology {
        let mut out = t.clone();
        for (b, c) in out.blocks.iter_mut().zip(&g.cells) {
            b.cells = *c;
        }
        for (v, law) in g.laws.iter().cloned() {
            match out
                .edges
                .iter_mut()
                .find(|e| edge_key(e.vertices[0], e.vertices[1]) == edge_key(v[0], v[1]))
            {
                Some(e) => e.distribution = law,
                None => out.edges.push(EdgeSpec {
                    vertices: v,
                    curve: Curve::Line,
                    distribution: law,
                }),
            }
        }
        out
    }

    /// The cell lengths along x of the edges from (x, y, z) = (x0, 0, 0)
    /// along the row, in order.
    fn along_x(t: &BlockTopology) -> Vec<f64> {
        let specs = edges_by_key(t);
        let mut out = Vec::new();
        for b in &t.blocks {
            let (p, q) = (b.vertices[0], b.vertices[1]);
            let e = edge(t, &specs, p, q, &|v| t.vertices[v].x).unwrap();
            let f = fractions(&e.law, b.cells[0], e.length).unwrap();
            let mut cells: Vec<f64> = f.windows(2).map(|w| (w[1] - w[0]) * e.length).collect();
            if e.from != p {
                cells.reverse();
            }
            out.extend(cells);
        }
        out
    }

    // Invariant (BS-24): the cells along the line grow from the cells
    // beside it and blend between edges of different own cells by at most
    // about the growth per cell (the rounding to the nearest count adds
    // up to a third here), the end cell beside the line is no longer than
    // the cells there, no sheet gets fewer cells than it had, and the
    // sheets across the line keep theirs. Breaking change: no count raised
    // (the cells stay long beside the cut), the end cells not scaled to
    // the count (laws that do not fit their edge), the own cells of the
    // edges left out of the size (a jump where two edges of different
    // cells meet), a two-sided law on two cells, or counts rounded up (the
    // first edge, which asks for 1.3 cells, split in two short ones). The
    // engine test sees the graded stretch as a whole, not its cells one by
    // one.
    #[test]
    fn the_cells_along_a_line_grow_from_the_cells_beside_it() {
        // a stretch like the twins': 1.5, 3, 1 and 1.5 long with 1, 3, 1
        // and 1 cells along it, finer cells beside its end at x = 7
        let t = row(&[0.0, 1.5, 4.5, 5.5, 7.0], &[1, 3, 1, 1]);
        let beside = [Beside {
            at: 7.0,
            length: 0.17,
        }];
        let g = along_line(
            &t,
            0..4,
            Vec3::ZERO,
            Vec3::new(1.0, 0.0, 0.0),
            &beside,
            1.25,
        )
        .unwrap();
        assert_eq!(g.sheets, 4);
        let counts: Vec<usize> = g.cells.iter().map(|c| c[0]).collect();
        assert!(counts.iter().zip([1, 3, 1, 1]).all(|(&n, m)| n >= m));
        assert!(g.raised >= 2, "{counts:?}");
        // the first edge asks for about 1.3 cells: it keeps its one
        assert_eq!(counts[0], 1, "{counts:?}");
        assert!(g.cells.iter().all(|c| c[1] == 1 && c[2] == 1));
        // one of the edges asks for two cells and takes a one-sided law
        assert!(counts.contains(&2), "{counts:?}");
        let cells = along_x(&graded(&t, &g));
        let last = cells[cells.len() - 1];
        assert!(last <= 0.17 + 1e-9 && last > 0.17 / 1.5, "{last}");
        let worst = cells
            .windows(2)
            .map(|w| w[0].max(w[1]) / w[0].min(w[1]))
            .fold(0.0, f64::max);
        assert!(worst < 1.25 * 4.0 / 3.0, "{worst}: {cells:?}");
        // a row whose edges have one size, with nothing beside, is left
        // as it was: no count raised and no law written
        let even = row(&[0.0, 1.0, 2.0], &[2, 2]);
        let g = along_line(&even, 0..2, Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0), &[], 1.25).unwrap();
        assert_eq!((g.sheets, g.raised, g.laws.len()), (2, 0, 0), "{g:?}");
        // without the cells beside, the own cells alone blend: the step
        // from 1.5 to 1 at x = 1.5 is graded
        let g = along_line(&t, 0..4, Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0), &[], 1.25).unwrap();
        let cells = along_x(&graded(&t, &g));
        let worst = cells
            .windows(2)
            .map(|w| w[0].max(w[1]) / w[0].min(w[1]))
            .fold(0.0, f64::max);
        assert!(worst < 1.25 * 4.0 / 3.0, "{worst}: {cells:?}");
    }

    // Invariant: only the sheets along the line whose blocks all lie in
    // the range are graded: a sheet that runs into a block beyond the
    // range (the pipe beyond a cut) and the sheets across the line keep
    // their counts and laws, a law an edge has keeps its end cells where
    // they are the shorter, and an edge that keeps one cell keeps its law.
    // Breaking change: a sheet graded into the blocks beyond, an edge's
    // wall spacing replaced by a longer one, or the law of a one-cell edge
    // written over (its wall spacing lost for a later count).
    #[test]
    fn only_the_sheets_along_the_line_inside_the_range_are_graded() {
        let mut t = row(&[0.0, 1.5, 4.5, 5.5, 7.0], &[1, 3, 1, 1]);
        // a block beyond the range on top of the last one: it shares the
        // last block's upper edges along x, so their sheet runs into it
        let top: Vec<usize> = [
            (5.5, 2.0, 0.0),
            (7.0, 2.0, 0.0),
            (5.5, 2.0, 1.0),
            (7.0, 2.0, 1.0),
        ]
        .iter()
        .map(|&(x, y, z)| {
            t.vertices.push(Vec3::new(x, y, z));
            t.vertices.len() - 1
        })
        .collect();
        // the last block's corners at y = 1: (5.5, 1, 0) = 14, (7, 1, 0)
        // = 18, (5.5, 1, 1) = 15, (7, 1, 1) = 19
        t.blocks.push(BlockSpec {
            vertices: [14, 18, top[1], top[0], 15, 19, top[3], top[2]],
            cells: [1, 1, 1],
            domain: "fluid".into(),
        });
        // a wall spacing at the start of the lower edges of the first
        // block (one cell, kept) and the second (three cells, graded)
        for vertices in [[0, 4], [4, 8]] {
            t.edges.push(EdgeSpec {
                vertices,
                curve: Curve::Line,
                distribution: Distribution::Geometric {
                    spacing: 0.01,
                    at: EdgeEnd::Start,
                },
            });
        }
        let beside = [Beside {
            at: 7.0,
            length: 0.17,
        }];
        let g = along_line(
            &t,
            0..4,
            Vec3::ZERO,
            Vec3::new(1.0, 0.0, 0.0),
            &beside,
            1.25,
        )
        .unwrap();
        // the last block's sheet along x now holds the block beyond: kept
        assert_eq!(g.sheets, 3);
        assert_eq!(g.cells[3], [1, 1, 1]);
        assert_eq!(g.cells[4], [1, 1, 1]);
        assert!(g.laws.iter().all(|(v, _)| v.iter().all(|&v| v < 16)));
        assert!(g.cells.iter().all(|c| c[1] == 1 && c[2] == 1));
        let law_of = |key| {
            g.laws
                .iter()
                .find(|(v, _)| edge_key(v[0], v[1]) == key)
                .map(|(_, l)| l.clone())
        };
        assert_eq!(g.cells[0][0], 1);
        assert_eq!(law_of((0, 4)), None);
        assert_eq!(g.cells[1][0], 3);
        match law_of((4, 8)) {
            Some(Distribution::Tanh { first, .. }) => assert!(first <= 0.01),
            Some(Distribution::Geometric {
                spacing,
                at: EdgeEnd::Start,
            }) => assert!(spacing <= 0.01),
            other => panic!("{other:?}"),
        }
    }

    // Invariant: the cells beside the vertices of a cut are the first
    // cells of the edges that leave them along the line, at whichever end
    // of the edge the vertex lies, as the edge's law makes them, measured
    // along the line, each edge once; edges across the line do not count.
    // Breaking change: the cell taken at the wrong end of the edge, edges
    // across the line counted, or an edge of two blocks counted twice (the
    // mean leans to the inner edges). No other test reads the cells of a
    // law at a cut.
    #[test]
    fn the_cells_beside_a_cut_are_the_first_cells_of_the_edges_that_leave_it() {
        let mut t = row(&[0.0, 2.0], &[5]);
        // one edge graded towards x = 2, given from its far end
        t.edges.push(EdgeSpec {
            vertices: [5, 1],
            curve: Curve::Line,
            distribution: Distribution::Tanh {
                first: 0.1,
                last: 0.6,
            },
        });
        let mut at_end = cells_beside(
            &t,
            0..1,
            &[4, 5, 6, 7],
            Vec3::ZERO,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        at_end.sort_by(f64::total_cmp);
        assert_eq!(at_end.len(), 4);
        assert!((at_end[0] - 0.1).abs() < 1e-6, "{at_end:?}");
        assert!(at_end[1..].iter().all(|&c| (c - 0.4).abs() < 1e-12));
        let mut at_start = cells_beside(
            &t,
            0..1,
            &[0, 1, 2, 3],
            Vec3::ZERO,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        at_start.sort_by(f64::total_cmp);
        assert!((at_start[3] - 0.6).abs() < 1e-6, "{at_start:?}");
        // a block beside the first in y shares its two upper edges along
        // x: each edge counts once
        let mut two = t.clone();
        let side: Vec<usize> = [
            (0.0, 2.0, 0.0),
            (0.0, 2.0, 1.0),
            (2.0, 2.0, 0.0),
            (2.0, 2.0, 1.0),
        ]
        .iter()
        .map(|&(x, y, z)| {
            two.vertices.push(Vec3::new(x, y, z));
            two.vertices.len() - 1
        })
        .collect();
        // the first block's corners at y = 1: (0, 1, 0) = 2, (2, 1, 0) =
        // 6, (0, 1, 1) = 3, (2, 1, 1) = 7
        two.blocks.push(BlockSpec {
            vertices: [2, 6, side[2], side[0], 3, 7, side[3], side[1]],
            cells: [5, 1, 1],
            domain: "fluid".into(),
        });
        let mut at = vec![4, 5, 6, 7];
        at.extend([side[2], side[3]]);
        let both = cells_beside(&two, 0..2, &at, Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        assert_eq!(both.len(), 6, "{both:?}");
        // a line across the row: no edge leaves the cut along it
        let across = cells_beside(
            &t,
            0..1,
            &[4, 5, 6, 7],
            Vec3::ZERO,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        assert!(across.is_empty());
    }

    // Invariant: an edge of three cells and more takes a two-sided law
    // with the end cells asked; on two cells, or where the two end cells
    // would fill nine tenths of the edge, a one-sided law hits the finer
    // end's cell (the one towards the cut); one cell takes none. Breaking
    // change: a two-sided law on two cells (Vinokur's law on two cells
    // hits neither end: 0.63 and 0.37 for 0.6 and 0.2 asked, so the cell
    // beside the finer side is 1.8 times as long as asked), or between end
    // cells that fill most of the edge (0.5, 0.05 and 0.45: a sliver in
    // the middle). The twins and the rows above do not reach either case
    // with a law that tells them apart.
    #[test]
    fn two_cells_or_long_end_cells_take_a_one_sided_law_from_the_finer_end() {
        let at_end = |spacing| Distribution::Geometric {
            spacing,
            at: EdgeEnd::End,
        };
        assert_eq!(law(0.6, 0.2, 1.0, 2), at_end(0.2));
        assert_eq!(
            law(0.2, 0.6, 1.0, 2),
            Distribution::Geometric {
                spacing: 0.2,
                at: EdgeEnd::Start
            }
        );
        assert_eq!(law(0.5, 0.45, 1.0, 3), at_end(0.45));
        assert_eq!(
            law(0.2, 0.3, 1.0, 3),
            Distribution::Tanh {
                first: 0.2,
                last: 0.3
            }
        );
        assert_eq!(law(0.2, 0.3, 1.0, 1), Distribution::Uniform);
        // the one-sided law hits the finer end's cell
        let f = fractions(&at_end(0.2), 2, 1.0).unwrap();
        assert!((1.0 - f[1] - 0.2).abs() < 1e-12, "{f:?}");
    }

    // Invariant: a graded law that an edge cannot hold refuses the
    // grading, with the edge named, and nothing is half written: here a
    // wall spacing of 1e-300, which the two-sided law cannot resolve in
    // floating point. Breaking change: the law written all the same (the
    // grid fails on it later, and the join falls back to interfaces). No
    // other test reaches a law that does not fit.
    #[test]
    fn a_law_an_edge_cannot_hold_refuses_the_grading() {
        let mut t = row(&[0.0, 1.5, 4.5, 5.5, 7.0], &[1, 3, 1, 1]);
        t.edges.push(EdgeSpec {
            vertices: [4, 8],
            curve: Curve::Line,
            distribution: Distribution::Geometric {
                spacing: 1e-300,
                at: EdgeEnd::Start,
            },
        });
        let beside = [Beside {
            at: 7.0,
            length: 0.17,
        }];
        let err = along_line(
            &t,
            0..4,
            Vec3::ZERO,
            Vec3::new(1.0, 0.0, 0.0),
            &beside,
            1.25,
        )
        .unwrap_err();
        assert!(err.contains("the edge 4–8 cannot hold 3 cells"), "{err}");
    }

    // Invariant: a size that asks for more cells along one edge than any
    // grid holds refuses the grading, with the reason, before anything is
    // allocated: here cells beside of 1e-300, which the sum of the cells
    // meets at the end of the row. Breaking change: the count taken as it
    // comes (it saturates at the largest count there is, and the law of
    // that many cells does not end: the test ran 10 minutes before it was
    // stopped; an engine test without the 60° rule for sources aborted on
    // memory). No other test asks for that many.
    #[test]
    fn a_size_that_asks_for_more_cells_than_a_grid_holds_is_refused() {
        let t = row(&[0.0, 1.5, 4.5, 5.5, 7.0], &[1, 3, 1, 1]);
        let beside = [Beside {
            at: 7.0,
            length: 1e-300,
        }];
        let err = along_line(
            &t,
            0..4,
            Vec3::ZERO,
            Vec3::new(1.0, 0.0, 0.0),
            &beside,
            1.25,
        )
        .unwrap_err();
        assert!(err.contains("more than 100000 cells"), "{err}");
    }

    // Invariant: a line without a direction, a growth of 1 or less and
    // cells beside without a positive length are refused. Breaking change:
    // one of the refusals left out (a division by zero or a size that
    // never grows).
    #[test]
    fn a_grading_without_a_line_or_a_growth_is_refused() {
        let t = row(&[0.0, 1.0], &[1]);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let ok = [Beside {
            at: 1.0,
            length: 0.1,
        }];
        assert!(along_line(&t, 0..1, Vec3::ZERO, Vec3::ZERO, &ok, 1.25).is_err());
        assert!(along_line(&t, 0..1, Vec3::ZERO, x, &ok, 1.0).is_err());
        let bad = [Beside {
            at: 1.0,
            length: 0.0,
        }];
        assert!(along_line(&t, 0..1, Vec3::ZERO, x, &bad, 1.25).is_err());
        assert!(along_line(&t, 0..2, Vec3::ZERO, x, &ok, 1.25).is_err());
        assert!(along_line(&t, 0..1, Vec3::ZERO, x, &ok, 1.25).is_ok());
    }

    /// The row of [`row`] moved out to x = 10 and beyond: about its
    /// distance from the z axis through (0, 0.5, 0), its edges along x run
    /// away from that line, and its edges along y and z keep their
    /// distance (those along y within 0.0125).
    fn ring(x: &[f64], counts: &[usize]) -> BlockTopology {
        let mut t = row(x, counts);
        for v in &mut t.vertices {
            v.x += 10.0;
        }
        t
    }

    /// The cell lengths along x of the row's lower edges, as in
    /// [`along_x`].
    fn widths(t: &BlockTopology, g: &Graded) -> Vec<f64> {
        along_x(&graded(t, g))
    }

    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
    const ON_Z: Vec3 = Vec3::new(0.0, 0.5, 0.0);

    // Invariant (BS-24): across a line, a ring of blocks one cell across
    // beside finer cells nearer the line takes cells that grow from those
    // by at most about the growth per cell, measured by the distance from
    // the line, its first cell about as thick as the cells beside it; the
    // edges along the line and round it keep their counts and laws.
    // Breaking change: the place measured along the line in place of the
    // distance from it (nothing runs away from the line: nothing graded),
    // or the inner blocks' cells left out of the size (the ring stays one
    // cell across). The engine test sees the graded chamber as a whole.
    #[test]
    fn the_cells_across_a_line_grow_from_the_finer_cells_nearer_it() {
        // two blocks 0.5 thick with 4 cells each (0.125), then a ring 2
        // thick with one cell
        let t = ring(&[0.0, 0.5, 1.0, 3.0], &[4, 4, 1]);
        let g = from_line(&t, 0..3, ON_Z, Z, 1.25).unwrap();
        assert_eq!(g.sheets, 3, "{g:?}");
        assert_eq!(g.raised, 1, "{g:?}");
        assert_eq!(g.cells[0], [4, 1, 1]);
        assert_eq!(g.cells[1], [4, 1, 1]);
        // 4 ln 5 = 6.4 cells from 0.125 growing by a quarter
        assert_eq!(g.cells[2], [6, 1, 1], "{g:?}");
        let cells = widths(&t, &g);
        assert_eq!(cells.len(), 14);
        let first = cells[8];
        assert!(first > 0.125 / 1.5 && first < 0.125 * 1.5, "{cells:?}");
        let worst = cells
            .windows(2)
            .map(|w| w[0].max(w[1]) / w[0].min(w[1]))
            .fold(0.0, f64::max);
        assert!(worst < 1.25 * 4.0 / 3.0, "{worst}: {cells:?}");
        // no law written on an edge along z or along y
        let x_edge = |v: [usize; 2]| (t.vertices[v[0]].x - t.vertices[v[1]].x).abs() > 0.4;
        assert!(g.laws.iter().all(|&(v, _)| x_edge(v)), "{g:?}");
    }

    // Invariant: across the line, a sheet whose blocks leave the range is
    // not graded, but its own cells still size the sheets beside it.
    // Breaking change: only the graded sheets' own cells taken as sources
    // (the ring beside a sheet that runs into the pipe beyond a cut keeps
    // its one cell), or a sheet graded into the blocks beyond.
    #[test]
    fn a_sheet_that_leaves_the_blocks_still_sizes_the_ring_beside_it() {
        let mut t = ring(&[0.0, 0.5, 2.5], &[4, 1]);
        // a block beyond the range on the first block's upper edges along
        // x: its sheet along x now runs out of the range
        let top: Vec<usize> = [
            (10.0, 2.0, 0.0),
            (10.5, 2.0, 0.0),
            (10.0, 2.0, 1.0),
            (10.5, 2.0, 1.0),
        ]
        .iter()
        .map(|&(x, y, z)| {
            t.vertices.push(Vec3::new(x, y, z));
            t.vertices.len() - 1
        })
        .collect();
        // the first block's corners at y = 1: (10, 1, 0) = 2, (10.5, 1, 0)
        // = 6, (10, 1, 1) = 3, (10.5, 1, 1) = 7
        t.blocks.push(BlockSpec {
            vertices: [2, 6, top[1], top[0], 3, 7, top[3], top[2]],
            cells: [4, 1, 1],
            domain: "fluid".into(),
        });
        let g = from_line(&t, 0..2, ON_Z, Z, 1.25).unwrap();
        assert_eq!((g.sheets, g.raised), (1, 1), "{g:?}");
        assert_eq!(g.cells[0], [4, 1, 1]);
        assert_eq!(g.cells[2], [4, 1, 1]);
        assert_eq!(g.cells[1], [6, 1, 1], "{g:?}");
        assert!(
            g.laws
                .iter()
                .all(|(v, _)| v.iter().all(|&v| (4..12).contains(&v))),
            "{g:?}"
        );
    }

    // Invariant: across the line too, a line without a direction and a
    // growth of 1 or less are refused. Breaking change: either refusal
    // left out of [`from_line`] (a division by zero or a size that never
    // grows).
    #[test]
    fn a_grading_across_a_line_without_a_direction_or_a_growth_is_refused() {
        let t = ring(&[0.0, 0.5, 2.5], &[4, 1]);
        assert!(from_line(&t, 0..2, ON_Z, Vec3::ZERO, 1.25).is_err());
        assert!(from_line(&t, 0..2, ON_Z, Z, 1.0).is_err());
        assert!(from_line(&t, 0..3, ON_Z, Z, 1.25).is_err());
        assert!(from_line(&t, 0..2, ON_Z, Z, 1.25).is_ok());
    }
}
