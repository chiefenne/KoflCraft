//! Benchmark of section layouts (BS-25, ALG-16;
//! research/automatic-rough-blocking.md) on ten sections: the layout from
//! the cross field against the template catalogue and against a medial
//! axis layout.
//!
//! The medial axis layouts are built here by hand, from the medial axis
//! of each section in closed form and the rule of medial axis subdivision
//! (Tam & Armstrong 1991; Price, Armstrong & Sabin 1995): every branch
//! point of the axis is joined to the wall points its circle touches, an
//! axis branch into a corner is dropped, a circle that touches the wall
//! along an arc is joined to the ends of the arc and to points at most a
//! quarter turn apart; the pieces this leaves are the patches when all
//! have four corners, else every piece with n corners is cut into n
//! patches through its centre and the middles of its sides. No general
//! medial axis code stands behind them: the comparison is of the layouts
//! the method gives at best.
//!
//! Every layout becomes the block topology of a straight duct of its
//! section (`block::section::extrude`), is gridded, smoothed by the
//! variational smoother and measured the same way: blocks, cells, folded
//! corners, the smallest scaled Jacobian (the gate of BS-31) and the
//! largest non-orthogonality.
//!
//! Run: `cargo run --release -p mesh-algorithms --example section_layout_benchmark [-- DIR]`
//! The table goes to stdout; with DIR, a picture of every layout there
//! (`SECTION-METHOD.svg`).

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::time::Instant;

use mesh_algorithms::block::cross_field::{self, Layout, Node, NodeKind, Options, Outline};
use mesh_algorithms::block::grid;
use mesh_algorithms::block::quality3d::measure;
use mesh_algorithms::block::section::{WALL, catalogue, extrude, from_quads};
use mesh_algorithms::block::variational::{VariationalOptions, smooth_variational};
use mesh_algorithms::planar::P2;

fn arc(centre: P2, radius: f64, from: f64, to: f64, pieces: usize) -> Vec<P2> {
    (0..=pieces)
        .map(|k| {
            let a = from + (to - from) * k as f64 / pieces as f64;
            [centre[0] + radius * a.cos(), centre[1] + radius * a.sin()]
        })
        .collect()
}

/// The sections: name, outline, sharp corners.
fn sections() -> Vec<(&'static str, Vec<P2>, Vec<usize>)> {
    let mut disc = arc([0.0, 0.0], 1.0, 0.0, TAU, 240);
    disc.pop();
    let mut quarter = vec![[0.0, 0.0]];
    quarter.extend(arc([0.0, 0.0], 1.0, 0.0, FRAC_PI_2, 60));
    let mut slot = arc([2.0, 0.0], 1.0, -FRAC_PI_2, FRAC_PI_2, 60);
    slot.extend(arc([-2.0, 0.0], 1.0, FRAC_PI_2, 3.0 * FRAC_PI_2, 60));
    let ellipse = (0..240)
        .map(|k| {
            let a = TAU * k as f64 / 240.0;
            [2.0 * a.cos(), a.sin()]
        })
        .collect();
    let mut rounded = Vec::new();
    for (k, c) in [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]]
        .iter()
        .enumerate()
    {
        let from = k as f64 * FRAC_PI_2;
        rounded.extend(arc(
            [0.7 * c[0], 0.7 * c[1]],
            0.3,
            from,
            from + FRAC_PI_2,
            15,
        ));
    }
    let triangle = (0..3)
        .map(|k| {
            let a = FRAC_PI_2 + TAU * k as f64 / 3.0;
            [a.cos(), a.sin()]
        })
        .collect();
    vec![
        ("disc", disc, vec![]),
        (
            "square",
            vec![[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]],
            vec![0, 1, 2, 3],
        ),
        (
            "rectangle 3:1",
            vec![[-3.0, -1.0], [3.0, -1.0], [3.0, 1.0], [-3.0, 1.0]],
            vec![0, 1, 2, 3],
        ),
        ("triangle", triangle, vec![0, 1, 2]),
        (
            "half disc",
            arc([0.0, 0.0], 1.0, 0.0, PI, 120),
            vec![0, 120],
        ),
        ("quarter disc", quarter, vec![0, 1, 61]),
        ("slot 3:1", slot, vec![]),
        ("ellipse 2:1", ellipse, vec![]),
        ("rounded square", rounded, vec![]),
        (
            "L-shape",
            vec![
                [0.0, 0.0],
                [2.0, 0.0],
                [2.0, 1.0],
                [1.0, 1.0],
                [1.0, 2.0],
                [0.0, 2.0],
            ],
            vec![0, 1, 2, 3, 4, 5],
        ),
    ]
}

/// The pieces of a medial axis subdivision as a layout: `pieces` are
/// counter-clockwise lists of indices into `points`; a point on the wall
/// is a wall node, any other an inner node.
fn subdivide(outline: &Outline, points: &[P2], pieces: &[Vec<usize>]) -> Result<Layout, String> {
    // on the wall: within the sag of the outline's chords under an arc
    let near = 0.1 * outline.spacing();
    let mut nodes: Vec<Node> = points
        .iter()
        .map(|&p| {
            let (arc, gap) = outline.nearest(p);
            let kind = if gap < near {
                let corner = (0..outline.points.len()).any(|i| {
                    outline.sharp[i]
                        && (outline.points[i][0] - p[0]).hypot(outline.points[i][1] - p[1]) < near
                });
                NodeKind::Wall { arc, corner }
            } else {
                NodeKind::Crossing
            };
            Node {
                at: if gap < near { outline.at_arc(arc) } else { p },
                kind,
            }
        })
        .collect();
    if pieces.iter().all(|p| p.len() == 4) {
        let quads = pieces.iter().map(|p| [p[0], p[1], p[2], p[3]]).collect();
        return from_quads(outline, nodes, quads);
    }
    // every piece through its centre and the middles of its sides
    let mut uses: HashMap<(usize, usize), usize> = HashMap::new();
    for piece in pieces {
        for k in 0..piece.len() {
            let (a, b) = (piece[k], piece[(k + 1) % piece.len()]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let mut middle: HashMap<(usize, usize), usize> = HashMap::new();
    let mut quads = Vec::new();
    for piece in pieces {
        let n = piece.len();
        let mut mids = Vec::with_capacity(n);
        for k in 0..n {
            let (a, b) = (piece[k], piece[(k + 1) % n]);
            let key = (a.min(b), a.max(b));
            let id = match middle.get(&key) {
                Some(&id) => id,
                None => {
                    let on_wall = match (nodes[a].kind, nodes[b].kind) {
                        (NodeKind::Wall { arc: from, .. }, NodeKind::Wall { arc: to, .. })
                            if uses[&key] == 1 =>
                        {
                            Some((from, to))
                        }
                        _ => None,
                    };
                    let node = match on_wall {
                        Some((from, to)) => {
                            let to = if to > from {
                                to
                            } else {
                                to + outline.perimeter()
                            };
                            let arc = (0.5 * (from + to)).rem_euclid(outline.perimeter());
                            Node {
                                at: outline.at_arc(arc),
                                kind: NodeKind::Wall { arc, corner: false },
                            }
                        }
                        None => Node {
                            at: [
                                0.5 * (nodes[a].at[0] + nodes[b].at[0]),
                                0.5 * (nodes[a].at[1] + nodes[b].at[1]),
                            ],
                            kind: NodeKind::Crossing,
                        },
                    };
                    nodes.push(node);
                    middle.insert(key, nodes.len() - 1);
                    nodes.len() - 1
                }
            };
            mids.push(id);
        }
        let mut centre = [0.0, 0.0];
        for &i in piece.iter().chain(&mids) {
            centre[0] += nodes[i].at[0] / (2 * n) as f64;
            centre[1] += nodes[i].at[1] / (2 * n) as f64;
        }
        nodes.push(Node {
            at: centre,
            kind: if n == 4 {
                NodeKind::Crossing
            } else {
                NodeKind::Singular(4 - n as i32)
            },
        });
        let c = nodes.len() - 1;
        for k in 0..n {
            quads.push([piece[k], mids[k], c, mids[(k + n - 1) % n]]);
        }
    }
    from_quads(outline, nodes, quads)
}

/// The medial axis layout of a section of the benchmark, by hand from its
/// medial axis (see the top of this file).
fn medial(name: &str, outline: &Outline) -> Result<Layout, String> {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let (points, pieces): (Vec<P2>, Vec<Vec<usize>>) = match name {
        // the axis is the centre; its circle is the wall: four spokes
        "disc" => (
            vec![[0.0, 0.0], [s, s], [-s, s], [-s, -s], [s, -s]],
            vec![vec![0, 1, 2], vec![0, 2, 3], vec![0, 3, 4], vec![0, 4, 1]],
        ),
        // the diagonals; the centre touches the four sides
        "square" => (
            vec![
                [0.0, 0.0],
                [-1.0, -1.0],
                [0.0, -1.0],
                [1.0, -1.0],
                [1.0, 0.0],
                [1.0, 1.0],
                [0.0, 1.0],
                [-1.0, 1.0],
                [-1.0, 0.0],
            ],
            vec![
                vec![1, 2, 0, 8],
                vec![3, 4, 0, 2],
                vec![5, 6, 0, 4],
                vec![7, 8, 0, 6],
            ],
        ),
        // the middle line between two branch points at (±2, 0)
        "rectangle 3:1" => (
            vec![
                [-2.0, 0.0],
                [2.0, 0.0],
                [-3.0, -1.0],
                [-2.0, -1.0],
                [2.0, -1.0],
                [3.0, -1.0],
                [3.0, 0.0],
                [3.0, 1.0],
                [2.0, 1.0],
                [-2.0, 1.0],
                [-3.0, 1.0],
                [-3.0, 0.0],
            ],
            vec![
                vec![2, 3, 0, 11],
                vec![3, 4, 1, 0],
                vec![4, 5, 6, 1],
                vec![6, 7, 8, 1],
                vec![1, 8, 9, 0],
                vec![9, 10, 11, 0],
            ],
        ),
        // the bisectors; the centre touches the middles of the sides
        "triangle" => {
            let c: Vec<P2> = (0..3)
                .map(|k| {
                    let a = FRAC_PI_2 + TAU * k as f64 / 3.0;
                    [a.cos(), a.sin()]
                })
                .collect();
            let mid = |a: P2, b: P2| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            (
                vec![
                    [0.0, 0.0],
                    c[0],
                    c[1],
                    c[2],
                    mid(c[0], c[1]),
                    mid(c[1], c[2]),
                    mid(c[2], c[0]),
                ],
                vec![vec![1, 4, 0, 6], vec![2, 5, 0, 4], vec![3, 6, 0, 5]],
            )
        }
        // the parabola y = (1 - x²)/2 from corner to corner, no branch
        // point: cut at its largest circle, which touches (0, 0) and (0, 1)
        "half disc" => (
            vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]],
            vec![vec![0, 1, 2], vec![0, 2, 3]],
        ),
        // three branches into the corners from the centre of the inscribed
        // circle, which touches both straight sides and the arc
        "quarter disc" => {
            let r = 1.0 / (1.0 + 2f64.sqrt());
            (
                vec![
                    [r, r],
                    [0.0, 0.0],
                    [r, 0.0],
                    [1.0, 0.0],
                    [s, s],
                    [0.0, 1.0],
                    [0.0, r],
                ],
                vec![vec![1, 2, 0, 6], vec![3, 4, 0, 2], vec![5, 6, 0, 4]],
            )
        }
        // the line between the centres of the two ends, whose circles
        // touch the wall along half a turn
        "slot 3:1" => (
            vec![
                [-2.0, 0.0],
                [2.0, 0.0],
                [-2.0, -1.0],
                [2.0, -1.0],
                [3.0, 0.0],
                [2.0, 1.0],
                [-2.0, 1.0],
                [-3.0, 0.0],
            ],
            vec![
                vec![2, 3, 1, 0],
                vec![0, 1, 5, 6],
                vec![1, 3, 4],
                vec![1, 4, 5],
                vec![0, 6, 7],
                vec![0, 7, 2],
            ],
        ),
        // the long axis between the centres of curvature of the tips, no
        // branch point: cut at its largest circle and joined to the tips
        "ellipse 2:1" => (
            vec![[0.0, 0.0], [2.0, 0.0], [0.0, 1.0], [-2.0, 0.0], [0.0, -1.0]],
            vec![vec![0, 1, 2], vec![0, 2, 3], vec![0, 3, 4], vec![0, 4, 1]],
        ),
        // the diagonals from the centre to the centres of the corner arcs,
        // whose circles touch the wall along a quarter turn
        "rounded square" => {
            let mut points = vec![[0.0, 0.0]];
            let mut pieces = Vec::new();
            for k in 0..4 {
                let (c, s) = ((k as f64 * FRAC_PI_2).cos(), (k as f64 * FRAC_PI_2).sin());
                let turn = |p: P2| [c * p[0] - s * p[1], s * p[0] + c * p[1]];
                // per quarter: side middle, start and end of the arc, its centre
                let first = points.len();
                points.extend([[1.0, 0.0], [1.0, 0.7], [0.7, 1.0], [0.7, 0.7]].map(turn));
                let next = 1 + 4 * ((k + 1) % 4);
                pieces.push(vec![0, first, first + 1, first + 3]);
                pieces.push(vec![0, first + 3, first + 2, next]);
                pieces.push(vec![first + 3, first + 1, first + 2]);
            }
            (points, pieces)
        }
        // a branch point where the circle touches both outer walls and the
        // re-entrant corner, one in each arm before its end
        "L-shape" => {
            let t = 2f64.sqrt() / (1.0 + 2f64.sqrt());
            (
                vec![
                    [t, t],
                    [1.5, 0.5],
                    [0.5, 1.5],
                    [0.0, 0.0],
                    [t, 0.0],
                    [1.5, 0.0],
                    [2.0, 0.0],
                    [2.0, 0.5],
                    [2.0, 1.0],
                    [1.5, 1.0],
                    [1.0, 1.0],
                    [1.0, 1.5],
                    [1.0, 2.0],
                    [0.5, 2.0],
                    [0.0, 2.0],
                    [0.0, 1.5],
                    [0.0, t],
                ],
                vec![
                    vec![3, 4, 0, 16],
                    vec![4, 5, 1, 0],
                    vec![5, 6, 7, 1],
                    vec![7, 8, 9, 1],
                    vec![0, 1, 9, 10],
                    vec![0, 10, 11, 2],
                    vec![2, 11, 12, 13],
                    vec![2, 13, 14, 15],
                    vec![0, 2, 15, 16],
                ],
            )
        }
        other => return Err(format!("no medial axis layout for {other}")),
    };
    subdivide(outline, &points, &pieces)
}

/// Grid, smooth and measure a layout; the row of the table.
fn row(layout: &Layout, perimeter: f64) -> String {
    // about 48 cells round the section, one layer
    let cell = perimeter / 48.0;
    let topology = match extrude(layout, cell, 2.0 * cell, 2) {
        Ok(t) => t,
        Err(e) => return format!("no topology: {e}"),
    };
    let mut g = match grid::build(&topology) {
        Ok(g) => g,
        Err(issues) => {
            return format!(
                "no grid: {}",
                issues.first().map_or("?", |i| i.message.as_str())
            );
        }
    };
    let (before, _) = measure(&g);
    let wall = topology.patches.iter().position(|p| p.name == WALL);
    let options = VariationalOptions {
        wall_patches: wall.into_iter().collect(),
        ..VariationalOptions::default()
    };
    let smoothed = smooth_variational(&mut g, &options);
    let (after, _) = measure(&g);
    format!(
        "{:2} blocks {:5} cells | before: folded {:3} sj {:5.2} | smoothed{}: folded {:3} sj {:5.2} non-orth {:4.1}",
        topology.blocks.len(),
        g.hexes.len(),
        before.folded_corners,
        before.min_scaled_jacobian,
        if smoothed.is_ok() { "" } else { " (failed)" },
        after.folded_corners,
        after.min_scaled_jacobian,
        after.max_deg,
    )
}

fn main() {
    let out = std::env::args().nth(1);
    for (name, points, corners) in sections() {
        let outline = match Outline::new(&points, &corners, 160) {
            Ok(o) => o,
            Err(e) => {
                println!("{name}: {e}");
                continue;
            }
        };
        println!("{name}");
        let started = Instant::now();
        let field = cross_field::layout(&points, &corners, &Options::default());
        let seconds = started.elapsed().as_secs_f64();
        match &field {
            Ok(l) => println!(
                "  cross field ({} singular, {seconds:.2} s): {}",
                l.singular.len(),
                row(l, outline.perimeter())
            ),
            Err(e) => println!("  cross field: {e}"),
        }
        let template = catalogue(&outline, 0.5);
        match &template {
            Ok(l) => println!(
                "  catalogue:                       {}",
                row(l, outline.perimeter())
            ),
            Err(e) => println!("  catalogue: {e}"),
        }
        let axis = medial(name, &outline);
        match &axis {
            Ok(l) => println!(
                "  medial axis:                     {}",
                row(l, outline.perimeter())
            ),
            Err(e) => println!("  medial axis: {e}"),
        }
        let Some(dir) = &out else {
            continue;
        };
        let stem = name.replace([' ', ':'], "_");
        for (layout, method) in [
            (&field, "cross-field"),
            (&template, "catalogue"),
            (&axis, "medial-axis"),
        ] {
            let Ok(layout) = layout else {
                continue;
            };
            let file = format!("{dir}/{stem}-{method}.svg");
            if let Err(e) = std::fs::write(&file, layout.svg()) {
                eprintln!("{file}: {e}");
            }
        }
    }
}
