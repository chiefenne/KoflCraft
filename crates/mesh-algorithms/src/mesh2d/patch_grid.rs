//! Cells for the patches of a cross field: counts of cells that fit
//! round every patch, and a grid in each (PL-19, ALG-16;
//! research/mesher-2d.md, step 2 part 3f).
//!
//! The patches ([`super::patches`]) are a T-mesh: a line that stopped on
//! another leaves a node on a side of the patch beyond. A grid of quads
//! needs a whole number of cells on every edge, and round every patch
//! the same number on the two sides that face each other. Counts chosen
//! edge by edge do not fit; the counts that fit are found on the
//! *strips* (Campen, Bommes & Kobbelt 2015):
//!
//! With every line traced on to the wall, the lines cut the section into
//! faces without a node on a side, and the faces line up in strips: from
//! a face through the side that faces the one it was entered by, until a
//! wall. Any whole number of cells across each strip, none included,
//! fits everywhere. An edge of the patches is crossed by the strips of
//! the pieces it is made of and has the sum of their cells.
//!
//! A strip gets the cells its pieces ask for at the size of the mesh
//! there: the mean of what they ask, or with [`Options::finest`] what
//! the piece that asks for the most asks. A strip thinner than half a
//! cell gets none: the lines on its two sides then lie in the same line
//! of the grid. An edge of the patches whose strips all got none gets
//! one cell.
//!
//! Each patch is then a grid of its counts: the nodes on an edge cut it
//! into pieces that each ask for the same number of cells (closer
//! together where the cells asked for are small), the nodes inside are
//! laid by transfinite interpolation (Gordon & Hall 1973), and the free
//! nodes are smoothed by the caller ([`Grid::smooth`]).

use std::collections::HashMap;

use super::blocks::Grid;
use super::patches::{self, Kind, On, Patches};
use super::{P2, add, dist, scale, sub};
use crate::block::cross_field::Field;

/// How the patches get their cells.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Options {
    pub patches: patches::Options,
    /// Along a strip the place that asks for the most cells across it
    /// decides; without it the mean of what all its places ask.
    pub finest: bool,
}

/// The patches of a field with their cells.
#[derive(Clone, Debug)]
pub struct Laid {
    pub patches: Patches,
    /// The cells along each edge of the patches.
    pub counts: Vec<usize>,
    /// The strips of the faces of all lines traced to the wall.
    pub strips: usize,
    /// The strips that got no cell.
    pub empty: usize,
    /// The edges that got a cell although their strips asked for none.
    pub raised: usize,
    /// The cells of all patches; the stretch of a cell is its patch.
    pub grid: Grid,
}

/// The cells a path asks for: its length in cells of the size there.
fn asks(points: &[P2], cell: &dyn Fn(P2) -> f64) -> f64 {
    points
        .windows(2)
        .map(|w| dist(w[0], w[1]) / cell(scale(add(w[0], w[1]), 0.5)))
        .sum()
}

/// The points that cut a path into `n` pieces that each ask for the same
/// number of cells: where the cells asked for are small the points lie
/// closer together.
fn spread(points: &[P2], n: usize, cell: &dyn Fn(P2) -> f64) -> Vec<P2> {
    let pieces: Vec<f64> = points.windows(2).map(|w| asks(w, cell)).collect();
    let total: f64 = pieces.iter().sum();
    let mut out = Vec::with_capacity(n.saturating_sub(1));
    let (mut k, mut before) = (0, 0.0);
    for i in 1..n {
        let want = total * i as f64 / n as f64;
        while k + 1 < pieces.len() && before + pieces[k] < want {
            before += pieces[k];
            k += 1;
        }
        let t = if pieces[k] > 0.0 {
            ((want - before) / pieces[k]).clamp(0.0, 1.0)
        } else {
            0.0
        };
        out.push(add(points[k], scale(sub(points[k + 1], points[k]), t)));
    }
    out
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// The edges of `fine` each edge of `coarse` is made of: the same line
/// or wall, within its span.
fn pieces(coarse: &Patches, fine: &Patches, laps: &[f64], tol: f64) -> Vec<Vec<usize>> {
    let mut by_place: HashMap<(bool, usize), Vec<usize>> = HashMap::new();
    let place = |on: On| match on {
        On::Line(l) => (true, l),
        On::Wall(k) => (false, k),
    };
    for (f, edge) in fine.edges.iter().enumerate() {
        by_place.entry(place(edge.on)).or_default().push(f);
    }
    coarse
        .edges
        .iter()
        .map(|e| {
            let candidates = by_place.get(&place(e.on)).map_or(&[][..], |v| &v[..]);
            candidates
                .iter()
                .copied()
                .filter(|&f| {
                    let piece = &fine.edges[f];
                    match e.on {
                        On::Line(_) => {
                            piece.span[0] >= e.span[0] - tol && piece.span[1] <= e.span[1] + tol
                        }
                        On::Wall(k) => {
                            // forward along the loop, over its start
                            let forward = |a: f64, b: f64| {
                                let d = (b - a).rem_euclid(laps[k]);
                                if d > laps[k] - tol { 0.0 } else { d }
                            };
                            forward(e.span[0], piece.span[0])
                                + forward(piece.span[0], piece.span[1])
                                <= forward(e.span[0], e.span[1]) + tol
                        }
                    }
                })
                .collect()
        })
        .collect()
}

/// The patches of a field with counts that fit and a grid in each
/// patch. `cell` is the size of a cell at a place.
///
/// Refused when the lines of the field are no layout (a face without
/// four corners, with the lines stopped on one another or all traced to
/// the wall), and with what [`Patches::of`] refuses.
pub fn lay(field: &Field, cell: &dyn Fn(P2) -> f64, o: &Options) -> Result<Laid, String> {
    let coarse = Patches::of(field, cell, &o.patches)?;
    if !coarse.complete() {
        return Err(format!(
            "the lines of the cross field are no layout: {} of their faces have no four corners",
            coarse.odd.len()
        ));
    }
    let traced = patches::Options {
        stop: false,
        ..o.patches
    };
    let fine = Patches::of(field, cell, &traced)?;
    if !fine.complete() {
        return Err(format!(
            "with all lines of the cross field traced to the wall, {} faces have no four corners: no strips to count cells on",
            fine.odd.len()
        ));
    }

    // the strips: the two sides of a face that face each other are
    // crossed by the same strip
    let mut strip: Vec<usize> = (0..fine.edges.len()).collect();
    for patch in &fine.patches {
        for s in 0..2 {
            let (a, b) = (&patch.sides[s], &patch.sides[s + 2]);
            if a.len() != 1 || b.len() != 1 {
                return Err(
                    "a face of the lines traced to the wall has a node on a side: no strips to count cells on"
                        .into(),
                );
            }
            let (a, b) = (find(&mut strip, a[0] / 2), find(&mut strip, b[0] / 2));
            strip[a] = b;
        }
    }
    let asked: Vec<f64> = fine.edges.iter().map(|e| asks(&e.points, cell)).collect();
    // of each strip: the sum, the number and the most of what is asked
    let mut wanted: HashMap<usize, (f64, usize, f64)> = HashMap::new();
    for (f, &asks) in asked.iter().enumerate() {
        let w = wanted.entry(find(&mut strip, f)).or_insert((0.0, 0, 0.0));
        *w = (w.0 + asks, w.1 + 1, w.2.max(asks));
    }
    let mut cells: HashMap<usize, usize> = wanted
        .iter()
        .map(|(&s, &(sum, n, most))| {
            let want = if o.finest { most } else { sum / n as f64 };
            (s, want.round() as usize)
        })
        .collect();

    // the edges of the patches as pieces of the strips
    let outline = field.outline();
    let laps: Vec<f64> = (0..=field.holes())
        .map(|k| outline.arc[outline.first[k + 1]] - outline.arc[outline.first[k]])
        .collect();
    let tol = 1e-9 * outline.perimeter();
    let length = |points: &[P2]| -> f64 { points.windows(2).map(|w| dist(w[0], w[1])).sum() };
    let within = pieces(&coarse, &fine, &laps, tol);
    for (e, inside) in within.iter().enumerate() {
        let whole = length(&coarse.edges[e].points);
        let parts: f64 = inside.iter().map(|&f| length(&fine.edges[f].points)).sum();
        if (whole - parts).abs() > 1e-6 * whole.max(outline.perimeter() * 1e-6) {
            return Err(
                "an edge of the patches is not made of the pieces all lines cut it into".into(),
            );
        }
    }
    let mut raised = 0;
    let counts = loop {
        let counts: Vec<usize> = within
            .iter()
            .map(|inside| {
                inside
                    .iter()
                    .map(|&f| cells[&find(&mut strip, f)])
                    .sum::<usize>()
            })
            .collect();
        let Some(e) = counts.iter().position(|&n| n == 0) else {
            break counts;
        };
        // the strip that asks for the most gets a cell
        let most = within[e]
            .iter()
            .copied()
            .max_by(|&a, &b| asked[a].total_cmp(&asked[b]))
            .ok_or("an edge of the patches without a piece")?;
        *cells.entry(find(&mut strip, most)).or_insert(0) += 1;
        raised += 1;
    };

    let grid = grid(&coarse, &counts, cell)?;
    Ok(Laid {
        counts,
        strips: cells.len(),
        empty: cells.values().filter(|&&n| n == 0).count(),
        raised,
        grid,
        patches: coarse,
    })
}

/// The grid of the patches with these cells along their edges: first the
/// nodes on the walls, which stay, then those on the lines and inside
/// the patches.
fn grid(found: &Patches, counts: &[usize], cell: &dyn Fn(P2) -> f64) -> Result<Grid, String> {
    let mut nodes: Vec<P2> = Vec::new();
    let mut of_node: Vec<usize> = vec![usize::MAX; found.nodes.len()];
    let mut along: Vec<Vec<usize>> = vec![Vec::new(); found.edges.len()];
    let mut free_from = 0;
    for on_wall in [true, false] {
        for (n, node) in found.nodes.iter().enumerate() {
            if matches!(node.kind, Kind::Corner { .. } | Kind::OnWall(_)) == on_wall {
                of_node[n] = nodes.len();
                nodes.push(node.at);
            }
        }
        for (e, edge) in found.edges.iter().enumerate() {
            if matches!(edge.on, On::Wall(_)) != on_wall {
                continue;
            }
            for at in spread(&edge.points, counts[e], cell) {
                along[e].push(nodes.len());
                nodes.push(at);
            }
        }
        if on_wall {
            free_from = nodes.len();
        }
    }
    // the nodes along a half-edge, without its last
    let run = |h: usize| -> Vec<usize> {
        let edge = &found.edges[h / 2];
        let mut out = vec![of_node[edge.nodes[h % 2]]];
        if h.is_multiple_of(2) {
            out.extend(&along[h / 2]);
        } else {
            out.extend(along[h / 2].iter().rev());
        }
        out
    };
    let mut cells: Vec<[usize; 4]> = Vec::new();
    let mut stretch: Vec<usize> = Vec::new();
    for (number, patch) in found.patches.iter().enumerate() {
        // the nodes of each side, from its first corner to its last
        let side = |s: usize| -> Vec<usize> {
            let mut out: Vec<usize> = patch.sides[s].iter().flat_map(|&h| run(h)).collect();
            out.push(of_node[found.tail(patch.sides[(s + 1) % 4][0])]);
            out
        };
        let (bottom, right) = (side(0), side(1));
        let (mut top, mut left) = (side(2), side(3));
        top.reverse();
        left.reverse();
        let (n, m) = (bottom.len() - 1, right.len() - 1);
        if top.len() != n + 1 || left.len() != m + 1 {
            return Err("the cells do not fit round a patch".into());
        }
        // the places of the nodes on the sides
        let place = |side: &[usize]| -> Vec<P2> { side.iter().map(|&v| nodes[v]).collect() };
        let (b, r, t, l) = (place(&bottom), place(&right), place(&top), place(&left));
        let corners = [b[0], b[n], t[n], t[0]];
        let mut ids = vec![vec![usize::MAX; m + 1]; n + 1];
        for i in 0..=n {
            ids[i][0] = bottom[i];
            ids[i][m] = top[i];
        }
        ids[0].copy_from_slice(&left);
        ids[n].copy_from_slice(&right);
        for i in 1..n {
            for j in 1..m {
                let (u, v) = (i as f64 / n as f64, j as f64 / m as f64);
                let mut at = [0.0, 0.0];
                for (point, weight) in [
                    (b[i], 1.0 - v),
                    (t[i], v),
                    (l[j], 1.0 - u),
                    (r[j], u),
                    (corners[0], -(1.0 - u) * (1.0 - v)),
                    (corners[1], -u * (1.0 - v)),
                    (corners[2], -u * v),
                    (corners[3], -(1.0 - u) * v),
                ] {
                    at = add(at, scale(point, weight));
                }
                ids[i][j] = nodes.len();
                nodes.push(at);
            }
        }
        for i in 0..n {
            for j in 0..m {
                cells.push([ids[i][j], ids[i + 1][j], ids[i + 1][j + 1], ids[i][j + 1]]);
                stretch.push(number);
            }
        }
    }
    Ok(Grid {
        nodes,
        cells,
        free_from,
        stretch,
        blocks: Vec::new(),
    })
}
