//! The blocks of a mesh of quads as a proposal to look at (PL-22).
//!
//! [`super::block_quads`] lays the blocks and reports each with its sides
//! along the edges of the finished mesh ([`super::quads::Block`]). Here
//! they become what an engineer, a file or an editor can read: the
//! **corners** where sides end, the **edges** between two corners with
//! their cells and with what lies across them (another block, the wall
//! layers, free quads, the boundary of the section), and for every block
//! its corners and the edges of its four sides. A side is cut wherever
//! what lies across it changes, so a block beside two shorter ones has two
//! edges on that side and the corner between them is a corner of the
//! proposal too.
//!
//! [`svg`] draws the proposal: the mesh faintly, the edges of the blocks
//! on it, the cell counts in the blocks, the nodes where three or five
//! cells meet, and the places with free quads numbered.

use std::collections::HashMap;
use std::fmt::Write as _;

use super::quads::{Report, key};
use super::{Mesh2, P2, quality};

/// What lies across an edge of a block.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Across {
    /// Another block: the edge has two.
    Block,
    /// The wall layers of a boundary, or the cells over a fan of them.
    Layers,
    /// Free quads, in a place where a block failed.
    FreeQuads,
    /// Nothing: the edge lies on the boundary of the section.
    Boundary,
}

/// A node of the mesh where a side of a block ends, or where what lies
/// across a side changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Corner {
    pub node: usize,
    /// The cells of the mesh that meet at it.
    pub cells: usize,
    /// Whether it lies on the boundary of the section.
    pub on_boundary: bool,
}

impl Corner {
    /// An inner node with another number of cells than four.
    pub fn irregular(&self) -> bool {
        !self.on_boundary && self.cells != 4
    }
}

/// A run of mesh edges between two corners, beside one block or between
/// two.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Edge {
    /// The corners at its ends.
    pub corners: [usize; 2],
    /// The nodes of the mesh along it, both ends included.
    pub nodes: Vec<usize>,
    /// The blocks beside it: one, or two for an edge between blocks.
    pub blocks: Vec<usize>,
    pub across: Across,
}

impl Edge {
    /// The cells along it.
    pub fn cells(&self) -> usize {
        self.nodes.len() - 1
    }
}

/// The corners and edges of the blocks of a mesh.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Proposal {
    pub corners: Vec<Corner>,
    pub edges: Vec<Edge>,
    /// Per block: its four corners counter-clockwise, the first where its
    /// side 0 starts.
    pub block_corners: Vec<[usize; 4]>,
    /// Per block and side: its edges in the order of the side, each with
    /// whether it runs the way the side does.
    pub block_edges: Vec<[Vec<(usize, bool)>; 4]>,
}

/// What a segment of a side has on its other side: a block, a place with
/// free quads, the layers or nothing.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Other {
    Block(usize),
    Free(usize),
    Layers,
    Nothing,
}

impl Proposal {
    /// The proposal of the blocks of `report` in `mesh`; empty when the
    /// mesh has no blocks.
    pub fn of(mesh: &Mesh2, report: &Report) -> Self {
        let Some(blocks) = report.blocks.as_ref() else {
            return Self::default();
        };
        let blocks = &blocks.laid;
        const NONE: usize = usize::MAX;
        let mut block_of = vec![NONE; mesh.cells.len()];
        for (b, block) in blocks.iter().enumerate() {
            for &cell in &block.quads {
                block_of[cell] = b;
            }
        }
        let mut region_of = vec![NONE; mesh.cells.len()];
        for (r, region) in report.regions.iter().enumerate() {
            for &cell in &region.cells {
                region_of[cell] = r;
            }
        }
        // the cells on either side of every edge of the mesh
        let mut beside: HashMap<(usize, usize), [usize; 2]> =
            HashMap::with_capacity(2 * mesh.cells.len());
        let mut cells_at = vec![0usize; mesh.nodes.len()];
        for (ci, cell) in mesh.cells.iter().enumerate() {
            for (k, &v) in cell.iter().enumerate() {
                cells_at[v] += 1;
                let both = beside
                    .entry(key(v, cell[(k + 1) % cell.len()]))
                    .or_insert([NONE; 2]);
                let slot = usize::from(both[0] != NONE);
                both[slot] = ci;
            }
        }
        let mut on_boundary = vec![false; mesh.nodes.len()];
        for edge in &mesh.boundary {
            for v in edge.nodes {
                on_boundary[v] = true;
            }
        }
        let other = |block: usize, a: usize, b: usize| -> Other {
            let both = beside.get(&key(a, b)).copied().unwrap_or([NONE; 2]);
            let across = if both[0] != NONE && block_of[both[0]] == block {
                both[1]
            } else {
                both[0]
            };
            if across == NONE {
                Other::Nothing
            } else if block_of[across] != NONE {
                Other::Block(block_of[across])
            } else if region_of[across] != NONE {
                Other::Free(region_of[across])
            } else {
                Other::Layers
            }
        };
        // every end of a side is a corner
        let mut out = Self::default();
        let mut corner_of: HashMap<usize, usize> = HashMap::new();
        let mut corner = |out: &mut Self, node: usize| -> usize {
            *corner_of.entry(node).or_insert_with(|| {
                out.corners.push(Corner {
                    node,
                    cells: cells_at[node],
                    on_boundary: on_boundary[node],
                });
                out.corners.len() - 1
            })
        };
        let mut ends = vec![false; mesh.nodes.len()];
        for block in blocks {
            for side in &block.sides {
                if let (Some(&first), Some(&last)) = (side.first(), side.last()) {
                    ends[first] = true;
                    ends[last] = true;
                }
            }
        }
        let mut edge_of: HashMap<(usize, usize), usize> = HashMap::new();
        for (b, block) in blocks.iter().enumerate() {
            let mut corners = [0; 4];
            let mut edges: [Vec<(usize, bool)>; 4] = Default::default();
            for (k, side) in block.sides.iter().enumerate() {
                corners[k] = corner(&mut out, side[0]);
                let mut from = 0;
                for i in 1..side.len() {
                    let here = other(b, side[i - 1], side[i]);
                    let cut = i + 1 == side.len()
                        || ends[side[i]]
                        || other(b, side[i], side[i + 1]) != here;
                    if !cut {
                        continue;
                    }
                    let mut nodes = side[from..=i].to_vec();
                    from = i;
                    // one edge for the two blocks beside it: stored from
                    // its end with the lower node
                    let forward = nodes[0] < nodes[nodes.len() - 1];
                    if !forward {
                        nodes.reverse();
                    }
                    let index = match edge_of.get(&(nodes[0], nodes[1])) {
                        Some(&index) => index,
                        None => {
                            let ends = [
                                corner(&mut out, nodes[0]),
                                corner(&mut out, nodes[nodes.len() - 1]),
                            ];
                            edge_of.insert((nodes[0], nodes[1]), out.edges.len());
                            out.edges.push(Edge {
                                corners: ends,
                                nodes,
                                blocks: Vec::new(),
                                across: match here {
                                    Other::Block(_) => Across::Block,
                                    Other::Free(_) => Across::FreeQuads,
                                    Other::Layers => Across::Layers,
                                    Other::Nothing => Across::Boundary,
                                },
                            });
                            out.edges.len() - 1
                        }
                    };
                    out.edges[index].blocks.push(b);
                    edges[k].push((index, forward));
                }
            }
            out.block_corners.push(corners);
            out.block_edges.push(edges);
        }
        out
    }

    /// The corners inside the section where three, five or another number
    /// of cells meet.
    pub fn irregular(&self) -> [usize; 3] {
        let mut out = [0; 3];
        for corner in self.corners.iter().filter(|c| c.irregular()) {
            match corner.cells {
                3 => out[0] += 1,
                5 => out[1] += 1,
                _ => out[2] += 1,
            }
        }
        out
    }
}

const COLOURS: [&str; 8] = [
    "#1f2933", "#d9480f", "#1971c2", "#2f9e44", "#9c36b5", "#e8590c", "#0c8599", "#c2255c",
];
const LAYERS: &str = "#d0ebff";
const BLOCK: &str = "#f8f9fa";
const FLAGGED: &str = "#ffec99";
const FREE: &str = "#ffd8a8";
const EDGE: &str = "#0b2e6b";
const THREE: &str = "#2f9e44";
const FIVE: &str = "#e03131";
const OTHER: &str = "#7048e8";

fn escaped(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;")
}

/// The picture of a proposal, `width` pixels wide: the mesh faintly with
/// the wall layers tinted, the edges of the blocks, in every block that
/// has the room its cells along its two directions (the text runs along
/// the first), the corners where
/// three or five cells meet, and the places with free quads numbered as
/// in `report.regions`. Blocks with a cell below the good limit are
/// yellow. `names` label the boundaries, and `notes` are the lines below
/// the picture. With `numbered`, the unit of the lengths, every block and
/// every corner has its number too, from 1, and a ruler in that unit is
/// below the picture.
pub fn svg(
    mesh: &Mesh2,
    report: &Report,
    proposal: &Proposal,
    names: &[String],
    notes: &[String],
    width: f64,
    numbered: Option<&str>,
) -> String {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for p in &mesh.nodes {
        for k in 0..2 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    let span = [(max[0] - min[0]).max(1e-300), (max[1] - min[1]).max(1e-300)];
    let s = (width - 20.0) / span[0];
    let below = span[1] * s + 20.0;
    let rows = 2 + names.len().div_ceil(4) + notes.len() + 2 * usize::from(numbered.is_some());
    let height = below + 18.0 * rows as f64 + 10.0;
    let at = |p: P2| (10.0 + (p[0] - min[0]) * s, 10.0 + (max[1] - p[1]) * s);
    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}" font-family="sans-serif">"#
    );
    let _ = writeln!(out, r#"<rect width="100%" height="100%" fill="white"/>"#);

    // what every cell is
    let laid = report.blocks.as_ref().map_or(&[][..], |b| &b.laid[..]);
    // what is neither block nor free quads is a cell of the wall layers
    // or of the cells over a fan of them
    let mut tint: Vec<&str> = vec![LAYERS; mesh.cells.len()];
    for block in laid {
        let colour = if block.least < quality::GOOD {
            FLAGGED
        } else {
            BLOCK
        };
        for &cell in &block.quads {
            tint[cell] = colour;
        }
    }
    for region in &report.regions {
        for &cell in &region.cells {
            tint[cell] = FREE;
        }
    }
    for fill in [LAYERS, BLOCK, FLAGGED, FREE] {
        if !tint.contains(&fill) {
            continue;
        }
        let _ = write!(
            out,
            r##"<path fill="{fill}" stroke="#adb5bd" stroke-width="0.3" stroke-linejoin="round" d=""##
        );
        for (cell, _) in mesh.cells.iter().zip(&tint).filter(|(_, t)| **t == fill) {
            for (i, &v) in cell.iter().enumerate() {
                let (x, y) = at(mesh.nodes[v]);
                let _ = write!(out, "{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" });
            }
            out.push('Z');
        }
        let _ = writeln!(out, r#""/>"#);
    }

    // the edges of the blocks
    let _ = write!(
        out,
        r#"<path fill="none" stroke="{EDGE}" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round" d=""#
    );
    for edge in &proposal.edges {
        for (i, &v) in edge.nodes.iter().enumerate() {
            let (x, y) = at(mesh.nodes[v]);
            let _ = write!(out, "{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" });
        }
    }
    let _ = writeln!(out, r#""/>"#);

    // the boundaries of the section
    let boundaries = mesh
        .boundary
        .iter()
        .map(|e| e.boundary + 1)
        .max()
        .unwrap_or(0);
    for b in 0..boundaries {
        let colour = COLOURS[b % COLOURS.len()];
        let _ = write!(
            out,
            r#"<path fill="none" stroke="{colour}" stroke-width="1.6" stroke-linecap="round" d=""#
        );
        for e in mesh.boundary.iter().filter(|e| e.boundary == b) {
            let ((x0, y0), (x1, y1)) = (at(mesh.nodes[e.nodes[0]]), at(mesh.nodes[e.nodes[1]]));
            let _ = write!(out, "M{x0:.2},{y0:.2}L{x1:.2},{y1:.2}");
        }
        let _ = writeln!(out, r#""/>"#);
    }

    // the number and the cells of every block, written along sides 0 and
    // 2: the first count is that of the cells the text runs along
    for (number, block) in laid.iter().enumerate() {
        let mut centre = [0.0, 0.0];
        let mut area = 0.0;
        for &cell in &block.quads {
            let points: Vec<P2> = mesh.cells[cell].iter().map(|&v| mesh.nodes[v]).collect();
            let (a, c) = quality::centroid(&points);
            area += a;
            centre = [centre[0] + a * c[0], centre[1] + a * c[1]];
        }
        if area <= 0.0 {
            continue;
        }
        let (x, y) = at([centre[0] / area, centre[1] / area]);
        let middle = |side: &[usize]| at(mesh.nodes[side[side.len() / 2]]);
        let [bottom, right, top, left] = [0, 1, 2, 3].map(|k| middle(&block.sides[k]));
        let along = (right.0 - left.0, right.1 - left.1);
        let long = along.0.hypot(along.1);
        // how high it is there, square to the text
        let high = area * s * s / long.max(1e-300);
        let high = high.min((top.0 - bottom.0).hypot(top.1 - bottom.1));
        let mut turn = along.1.atan2(along.0).to_degrees();
        if turn > 90.0 {
            turn -= 180.0;
        } else if turn <= -90.0 {
            turn += 180.0;
        }
        let cells = format!("{}×{}", block.cells[0], block.cells[1]);
        let label = if numbered.is_some() {
            format!("{}: {cells}", number + 1)
        } else {
            cells
        };
        // as large as the block lets it be; one too small for its cells
        // to be read has its number alone, to zoom in on
        let size = |text: &str, long: f64, high: f64| {
            (0.85 * long / (0.6 * text.chars().count() as f64))
                .min(0.7 * high)
                .min(10.0)
        };
        let (label, size) = match size(&label, long, high) {
            fits if fits >= 5.0 => (label, fits),
            _ if numbered.is_some() => {
                let label = (number + 1).to_string();
                let upright = size(&label, long.min(high), long.min(high));
                turn = 0.0;
                (label, upright.max(1.0))
            }
            _ => continue,
        };
        let _ = writeln!(
            out,
            r##"<text x="{x:.2}" y="{y:.2}" dy="0.35em" transform="rotate({turn:.1} {x:.2} {y:.2})" text-anchor="middle" font-size="{size:.1}" fill="#1f2933" stroke="white" stroke-width="{:.2}" paint-order="stroke">{label}</text>"##,
            0.25 * size
        );
    }

    // the inner nodes where three or five cells meet: at corners of the
    // blocks, and inside the free quads
    let mut cells_at = vec![0usize; mesh.nodes.len()];
    for &v in mesh.cells.iter().flatten() {
        cells_at[v] += 1;
    }
    for edge in &mesh.boundary {
        for v in edge.nodes {
            cells_at[v] = 0;
        }
    }
    for (v, &cells) in cells_at.iter().enumerate() {
        let colour = match cells {
            0 | 4 => continue,
            3 => THREE,
            5 => FIVE,
            _ => OTHER,
        };
        let (x, y) = at(mesh.nodes[v]);
        let _ = writeln!(
            out,
            r#"<circle cx="{x:.2}" cy="{y:.2}" r="3.6" fill="{colour}" stroke="white" stroke-width="1"/>"#
        );
    }

    if numbered.is_some() {
        corner_numbers(&mut out, mesh, proposal, &at, width);
    }

    // the places with free quads, numbered
    for (r, region) in report.regions.iter().enumerate() {
        // on the cell of the place that is nearest to its middle
        let middle = [
            0.5 * (region.min[0] + region.max[0]),
            0.5 * (region.min[1] + region.max[1]),
        ];
        let centre = region
            .cells
            .iter()
            .map(|&cell| {
                let points: Vec<P2> = mesh.cells[cell].iter().map(|&v| mesh.nodes[v]).collect();
                quality::centroid(&points).1
            })
            .min_by(|a, b| super::dist(*a, middle).total_cmp(&super::dist(*b, middle)))
            .unwrap_or(middle);
        let (x, y) = at(centre);
        let _ = writeln!(
            out,
            r##"<circle cx="{x:.2}" cy="{y:.2}" r="9" fill="#e8590c" stroke="white" stroke-width="1.5"/><text x="{x:.2}" y="{:.2}" text-anchor="middle" font-size="11" font-weight="700" fill="white">{}</text>"##,
            y + 4.0,
            r + 1
        );
    }

    // below the picture: what the marks mean, the names, the notes
    enum Mark {
        Line,
        Swatch(&'static str),
        Dot(&'static str),
    }
    let mut marks = vec![
        (
            Mark::Line,
            if numbered.is_some() {
                "edge of a block (12: 8×4 is block 12, 8 cells along the text and 4 across; blue numbers: corners)"
            } else {
                "edge of a block (8×4: 8 cells along the text and 4 across)"
            },
        ),
        (Mark::Swatch(LAYERS), "wall layers"),
    ];
    if tint.contains(&FLAGGED) {
        marks.push((
            Mark::Swatch(FLAGGED),
            "block with a cell below the good limit",
        ));
    }
    if !report.regions.is_empty() {
        marks.push((Mark::Swatch(FREE), "free quads where a block failed"));
    }
    marks.push((Mark::Dot(THREE), "three cells meet"));
    marks.push((Mark::Dot(FIVE), "five cells meet"));
    let mut y = below + 12.0;
    let mut x = 10.0;
    for (mark, text) in marks {
        let _ = match mark {
            Mark::Line => write!(
                out,
                r#"<rect x="{x:.0}" y="{:.0}" width="22" height="3" fill="{EDGE}"/>"#,
                y - 5.5
            ),
            Mark::Swatch(fill) => write!(
                out,
                r##"<rect x="{x:.0}" y="{:.0}" width="22" height="10" fill="{fill}" stroke="#adb5bd" stroke-width="0.5"/>"##,
                y - 9.0
            ),
            Mark::Dot(fill) => write!(
                out,
                r#"<circle cx="{:.0}" cy="{:.0}" r="3.6" fill="{fill}"/>"#,
                x + 11.0,
                y - 4.0
            ),
        };
        let _ = writeln!(
            out,
            r##"<text x="{:.0}" y="{y:.0}" font-size="12" fill="#1f2933">{}</text>"##,
            x + 30.0,
            escaped(text)
        );
        x += 46.0 + 6.4 * text.chars().count() as f64;
    }
    y += 18.0;
    for (b, name) in names.iter().enumerate() {
        let x = 10.0 + (b % 4) as f64 * (width - 20.0) / 4.0;
        let row = y + 18.0 * (b / 4) as f64;
        let colour = COLOURS[b % COLOURS.len()];
        let _ = writeln!(
            out,
            r##"<rect x="{x:.0}" y="{:.0}" width="22" height="4" fill="{colour}"/><text x="{:.0}" y="{row:.0}" font-size="12" fill="#1f2933">{}</text>"##,
            row - 6.0,
            x + 30.0,
            escaped(name)
        );
    }
    y += 18.0 * names.len().div_ceil(4) as f64;
    for note in notes {
        let _ = writeln!(
            out,
            r##"<text x="10" y="{y:.0}" font-size="12" fill="#1f2933">{}</text>"##,
            escaped(note)
        );
        y += 18.0;
    }
    if let Some(unit) = numbered {
        ruler(&mut out, s, y, unit);
    }
    out.push_str("</svg>\n");
    out
}

/// The number of every corner in blue beside it, in the widest gap
/// between its edges, as large as the shortest of them lets it be.
fn corner_numbers(
    out: &mut String,
    mesh: &Mesh2,
    proposal: &Proposal,
    at: &dyn Fn(P2) -> (f64, f64),
    width: f64,
) {
    let mut ways: Vec<Vec<f64>> = vec![Vec::new(); proposal.corners.len()];
    let mut short = vec![f64::INFINITY; proposal.corners.len()];
    for edge in &proposal.edges {
        let path: Vec<(f64, f64)> = edge.nodes.iter().map(|&v| at(mesh.nodes[v])).collect();
        let long: f64 = path
            .windows(2)
            .map(|w| (w[1].0 - w[0].0).hypot(w[1].1 - w[0].1))
            .sum();
        let n = path.len();
        for (corner, from, to) in [
            (edge.corners[0], path[0], path[1]),
            (edge.corners[1], path[n - 1], path[n - 2]),
        ] {
            ways[corner].push((to.1 - from.1).atan2(to.0 - from.0));
            short[corner] = short[corner].min(long);
        }
    }
    for (number, corner) in proposal.corners.iter().enumerate() {
        let ways = &mut ways[number];
        ways.sort_by(f64::total_cmp);
        let turn = std::f64::consts::TAU;
        let (gap, way) = (0..ways.len())
            .map(|k| {
                let next = ways.get(k + 1).copied().unwrap_or(ways[0] + turn);
                (next - ways[k], 0.5 * (next + ways[k]))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap_or((turn, 0.0));
        let label = (number + 1).to_string();
        let size = (0.3 * short[number]).clamp(1.0, 9.0);
        // clear of the dot at the corner and of the edges beside the gap
        let wide = 0.3 * size * label.len() as f64;
        let off =
            (0.6 * size.max(wide) / (0.5 * gap).sin().abs().max(0.4)).max(0.6 * size) + 0.35 * size;
        let (x, y) = at(mesh.nodes[corner.node]);
        let (x, y) = (x + off * way.cos(), y + off * way.sin());
        let x = x.clamp(wide + 1.0, width - wide - 1.0);
        let _ = writeln!(
            out,
            r##"<text class="corner" x="{x:.2}" y="{y:.2}" dy="0.35em" text-anchor="middle" font-size="{size:.1}" font-weight="700" fill="#1864ab" stroke="white" stroke-width="{:.2}" paint-order="stroke">{label}</text>"##,
            0.25 * size
        );
    }
}

/// A ruler of ten parts at height `y`, `s` pixels to the unit: 1, 2 or 5
/// times a power of ten long, a fifth of 1600 pixels at most.
fn ruler(out: &mut String, s: f64, y: f64, unit: &str) {
    let most = 320.0 / s;
    let power = 10f64.powf(most.log10().floor());
    let long = [5.0, 2.0, 1.0]
        .into_iter()
        .map(|k| k * power)
        .find(|&l| l <= most)
        .unwrap_or(power);
    let (x, y) = (12.0, y + 6.0);
    let mut path = format!("M{x:.2},{y:.2}H{:.2}", x + long * s);
    for k in 0..=10 {
        let tick = if k % 5 == 0 { 9.0 } else { 5.0 };
        let _ = write!(
            path,
            "M{:.2},{y:.2}v-{tick}",
            x + 0.1 * f64::from(k) * long * s
        );
    }
    let _ = writeln!(
        out,
        r##"<path class="ruler" fill="none" stroke="#1f2933" stroke-width="1" d="{path}"/><text x="{:.0}" y="{y:.0}" font-size="12" fill="#1f2933">{} {} long, {} from tick to tick; x to the right, y up</text>"##,
        x + long * s + 10.0,
        short_number(long),
        escaped(unit),
        short_number(0.1 * long)
    );
}

/// A number with its rounding taken off.
fn short_number(x: f64) -> String {
    let text = format!("{x:.9}");
    text.trim_end_matches('0').trim_end_matches('.').to_owned()
}

/// Pictures of [`svg`] below each other as one, each under its title; an
/// empty picture leaves its title alone.
pub fn stacked(parts: &[(&str, &str)]) -> String {
    const TITLE: f64 = 34.0;
    // the number after `key="` in the opening tag of a picture
    let size = |picture: &str, key: &str| -> f64 {
        let tag = picture.split('>').next().unwrap_or("");
        tag.split(&format!(r#" {key}=""#))
            .nth(1)
            .and_then(|rest| rest.split('"').next())
            .and_then(|number| number.parse().ok())
            .unwrap_or(0.0)
    };
    let width = parts
        .iter()
        .map(|(_, picture)| size(picture, "width"))
        .fold(0.0, f64::max);
    let height: f64 = parts
        .iter()
        .map(|(_, picture)| TITLE + size(picture, "height"))
        .sum();
    let mut out = format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}" font-family="sans-serif">"#
    );
    out.push('\n');
    let _ = writeln!(out, r#"<rect width="100%" height="100%" fill="white"/>"#);
    let mut y = 0.0;
    for (title, picture) in parts {
        let _ = writeln!(
            out,
            r##"<text x="10" y="{:.0}" font-size="16" font-weight="700" fill="#1f2933">{}</text>"##,
            y + 23.0,
            escaped(title)
        );
        y += TITLE;
        if let Some(rest) = picture.strip_prefix("<svg ") {
            let _ = write!(out, r#"<svg y="{y:.0}" {rest}"#);
        }
        y += size(picture, "height");
    }
    out.push_str("</svg>\n");
    out
}
