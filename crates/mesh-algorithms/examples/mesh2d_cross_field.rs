//! The cross field as a second layout of the inside of a 2D part,
//! measured against the blocks along the centre lines (PL-19, ALG-16;
//! research/mesher-2d.md, step 2 parts 3b to 3e).
//!
//! Both get the same region: what the wall layers leave, at twice the
//! size, with its corners (`block_quads::inside`). The field
//! (`mesh2d::field::of`) takes every rounding it does not resolve as
//! corners on the wall, puts a place where five blocks meet onto the
//! wall where a cell has no room between, and gives the singular points
//! a layout along it would have in the flow: the inner nodes where three
//! or five blocks meet. Measured on the six test outlines: the fewest such nodes any quad
//! mesh has, the nodes and the blocks of the centre-line layout with the
//! time of its whole mesh, and of the field the corners that send lines,
//! the singular points with how many lie within three of its mesh sizes
//! of a wall, the lines and its time. A field is refused when the points
//! its start finds do not add up to what the corners and holes call for.
//!
//! A second table has what the lines of each field come to as patches
//! (`mesh2d::patches`): the lines the field gave and those kept, the
//! lines that ended at a corner or a point they passed within half a
//! cell and those that stopped on a line that was there first, the
//! patches of four corners and the faces that are none, the nodes on
//! the sides of patches, the patches thinner than half a cell of the
//! mesh there, and the least and the widest corner of a patch. A third
//! table has the classical layout it is measured against, the
//! partition by all lines traced to the wall, and each of the two rules
//! alone: the faces, those that are no patches and the thin ones.
//!
//! Run: `cargo run --release -p mesh-algorithms --example mesh2d_cross_field [-- DIR] [points N]`
//! The tables go to stdout; with DIR, three pictures of every outline
//! there (`OUTLINE-field.svg`, `OUTLINE-patches.svg` and, with all
//! lines traced to the wall, `OUTLINE-all-lines.svg`). `points N` sets
//! the wall points of the field's triangulation (400).
//!
//! `... --example mesh2d_cross_field -- theory` measures where the field
//! puts the four points round a round hole in a wide square, against the
//! 1.1269 radii of the theory.

use std::fmt::Write as _;
use std::time::Instant;

use mesh_algorithms::block::cross_field::{End, Field, Hole, Options, Start};
use mesh_algorithms::mesh2d::patches::{self, Patches};
use mesh_algorithms::mesh2d::{P2, block_quads, field};

#[path = "../../../test-fixtures/outlines2d.rs"]
mod outlines;

/// The patches thinner than half a cell of the mesh at their middle.
fn thin(found: &Patches, cell: &dyn Fn(P2) -> f64) -> usize {
    found
        .patches
        .iter()
        .filter(|patch| {
            let c = found.corners(patch);
            let middle = c.iter().fold([0.0, 0.0], |m, &n| {
                [
                    m[0] + 0.25 * found.nodes[n].at[0],
                    m[1] + 0.25 * found.nodes[n].at[1],
                ]
            });
            found.width(patch) < 0.5 * cell(middle)
        })
        .count()
}

/// The walls, the singular points and the lines that leave them.
fn picture(field: &Field) -> String {
    let o = field.outline();
    let (mut lo, mut hi) = (o.points[0], o.points[0]);
    for p in &o.points {
        lo = [lo[0].min(p[0]), lo[1].min(p[1])];
        hi = [hi[0].max(p[0]), hi[1].max(p[1])];
    }
    let s = 1200.0 / (hi[0] - lo[0]);
    let at = |p: P2| (10.0 + s * (p[0] - lo[0]), 10.0 + s * (hi[1] - p[1]));
    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="1220" height="{:.0}" font-family="sans-serif">"#,
        20.0 + s * (hi[1] - lo[1])
    );
    for line in field.separatrices() {
        let colour = match line.end {
            End::Open => "#e03131",
            _ => "#868e96",
        };
        let _ = write!(
            out,
            r#"<path fill="none" stroke="{colour}" stroke-width="0.8" d=""#
        );
        for (i, &p) in line.points.iter().enumerate() {
            let (x, y) = at(p);
            let _ = write!(out, "{}{x:.1},{y:.1}", if i == 0 { "M" } else { "L" });
        }
        let _ = writeln!(out, r#""/>"#);
    }
    for k in 0..=o.holes() {
        let _ = write!(
            out,
            r##"<path fill="none" stroke="#0b2e6b" stroke-width="1.6" d=""##
        );
        for (i, &p) in o.lap(k).iter().enumerate() {
            let (x, y) = at(p);
            let _ = write!(out, "{}{x:.1},{y:.1}", if i == 0 { "M" } else { "L" });
        }
        let _ = writeln!(out, r#"Z"/>"#);
    }
    for point in &field.singular {
        let (x, y) = at(point.at);
        let colour = if point.index > 0 {
            "#2f9e44"
        } else {
            "#e03131"
        };
        let _ = writeln!(
            out,
            r#"<circle cx="{x:.1}" cy="{y:.1}" r="4" fill="{colour}" stroke="white"/>"#
        );
    }
    out.push_str("</svg>\n");
    out
}

/// The four points round a round hole in a wide square against the
/// theory: a point of index −1 at the distance d from the middle of a
/// hole of radius r is pulled by the hole like by a point of index 8 in
/// its middle (the turn of the hole and the mirror points that keep the
/// angle on its wall) and pushed by its own mirror point at r²/d and by
/// the three others and theirs; with u = (d/r)² the pull and the push
/// balance where u/(u − 1) + u/(u + 1) + 2u²/(u² + 1) = 13/2.
fn theory() {
    let (mut low, mut high) = (1.01f64, 2.0f64);
    for _ in 0..80 {
        let u = 0.5 * (low + high);
        if u / (u - 1.0) + u / (u + 1.0) + 2.0 * u * u / (u * u + 1.0) > 6.5 {
            low = u;
        } else {
            high = u;
        }
    }
    println!("theory: {:.4} radii", low.sqrt());
    let outline = [[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
    let hole: Vec<P2> = (0..160)
        .map(|k| {
            let a = std::f64::consts::TAU * k as f64 / 160.0;
            [0.5 * a.cos(), 0.5 * a.sin()]
        })
        .collect();
    let holes = [Hole {
        points: &hole,
        ..Hole::default()
    }];
    println!("| Wall points | Mesh size over the radius | Distance over the radius | Time |");
    println!("|---:|---:|---|---:|");
    for wall_points in [240, 480, 720, 960] {
        let o = Options {
            wall_points,
            refine_steps: 30,
            ..Options::default()
        };
        let start = Instant::now();
        match Field::with_holes(&outline, &[0, 1, 2, 3], &[], &holes, &o) {
            Ok(field) => {
                let radii: Vec<f64> = field
                    .singular
                    .iter()
                    .map(|s| (s.at[0] * s.at[0] + s.at[1] * s.at[1]).sqrt() / 0.5)
                    .collect();
                let (least, most) = radii
                    .iter()
                    .fold((f64::INFINITY, 0.0f64), |(a, b), &r| (a.min(r), b.max(r)));
                println!(
                    "| {wall_points} | {:.3} | {least:.4} to {most:.4} ({} points) | {:.1} s |",
                    field.mesh_size() / 0.5,
                    radii.len(),
                    start.elapsed().as_secs_f64()
                );
            }
            Err(e) => println!("| {wall_points} | | refused: {e} | |"),
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "theory") {
        theory();
        return;
    }
    let mut dir = None;
    let mut wall_points = 400;
    let mut k = 0;
    while k < args.len() {
        if args[k] == "points" {
            wall_points = args
                .get(k + 1)
                .and_then(|v| v.parse().ok())
                .unwrap_or(wall_points);
            k += 2;
        } else {
            dir = Some(args[k].clone());
            k += 1;
        }
    }
    let o = Options {
        wall_points,
        ..Options::default()
    };
    println!(
        "| Outline | Loops | Fewest | Centre lines: nodes | blocks | time | Field: corners with lines | points | within 3 mesh sizes of a wall | lines (open) | time |"
    );
    println!("|---|---:|---:|---:|---:|---:|---:|---|---:|---|---:|");
    let mut patch_rows: Vec<String> = Vec::new();
    let mut rule_rows: Vec<String> = Vec::new();
    for (name, outline, options) in outlines::cases() {
        let start = Instant::now();
        let blocks = block_quads::mesh(&outline, &options);
        let blocks_time = start.elapsed().as_secs_f64();
        let centre = match &blocks {
            Ok((_, report)) => format!(
                "{} | {} | {} | {:.0} ms",
                report.least_irregular,
                report.irregular.total(),
                report.blocks.as_ref().map_or(0, |b| b.laid.len()),
                1e3 * blocks_time
            ),
            Err(e) => format!("| refused: {} | |", e.message),
        };
        let (inside, size) = match block_quads::inside_with_size(&outline, &options) {
            Ok(inside) => inside,
            Err(e) => {
                println!("| {name} | | {centre} | | no inside: {} | | | |", e.message);
                continue;
            }
        };
        let start = Instant::now();
        let made = field::of(&inside, &o);
        let seconds = start.elapsed().as_secs_f64();
        let row = match &made {
            Ok(f) => {
                let near = f
                    .singular
                    .iter()
                    .filter(|s| f.nearest_wall(s.at).1 < 3.0 * f.mesh_size())
                    .count();
                let lines = f.separatrices();
                let open = lines.iter().filter(|l| l.end == End::Open).count();
                let mut corners: Vec<usize> = lines
                    .iter()
                    .filter_map(|l| match l.start {
                        Start::Corner(i) => Some(i),
                        Start::Singular(_) => None,
                    })
                    .collect();
                corners.sort_unstable();
                corners.dedup();
                format!(
                    "{} | {} | {near} | {} ({open}) | {seconds:.1} s",
                    corners.len(),
                    f.singular.len(),
                    lines.len()
                )
            }
            // the sum found and the sum wanted are at the end of the reason
            Err(e) => match e.rsplit_once("(singular points of total index ") {
                Some((_, sums)) => format!(
                    "| refused: index {} | | | {seconds:.1} s",
                    sums.trim_end_matches(')')
                        .replace(" where the corners call for ", " found, wanted ")
                ),
                None => format!("| refused: {e} | | | {seconds:.1} s"),
            },
        };
        println!("| {name} | {} | {centre} | {row} |", inside.loops.len());
        if let (Some(dir), Ok(f)) = (&dir, &made) {
            let file = format!("{dir}/{}-field.svg", name.replace(' ', "-"));
            if let Err(e) = std::fs::write(&file, picture(f)) {
                eprintln!("{file}: {e}");
            }
        }
        if let Ok(f) = &made {
            let start = Instant::now();
            let row = match Patches::of(f, &|p| size.at(p), &patches::Options::default()) {
                Ok(found) => {
                    let thin = thin(&found, &|p| size.at(p));
                    let (least, widest) = found
                        .patches
                        .iter()
                        .flat_map(|patch| found.angles(patch, 2.0 * f.mesh_size()))
                        .fold((f64::INFINITY, 0.0_f64), |(lo, hi), a| {
                            (lo.min(a), hi.max(a))
                        });
                    if let Some(dir) = &dir {
                        let file = format!("{dir}/{}-patches.svg", name.replace(' ', "-"));
                        if let Err(e) = std::fs::write(&file, found.svg(1220.0)) {
                            eprintln!("{file}: {e}");
                        }
                    }
                    format!(
                        "{} | {} | {} | {} | {} | {} | {} | {thin} | {:.0}° | {:.0}° | {:.0} ms",
                        found.traced,
                        found.lines,
                        found.joined,
                        found.stopped,
                        found.patches.len(),
                        found.odd.len(),
                        found.tees(),
                        least.to_degrees(),
                        widest.to_degrees(),
                        1e3 * start.elapsed().as_secs_f64()
                    )
                }
                Err(e) => format!("refused: {e}"),
            };
            patch_rows.push(format!("| {name} | {row} |"));
            // the classical layout and each rule alone
            let mut row = format!("| {name} |");
            for (bend, stop) in [(0.0, false), (0.0, true), (1.0 / 3.0, false)] {
                let o = patches::Options {
                    bend,
                    stop,
                    ..patches::Options::default()
                };
                let _ = match Patches::of(f, &|p| size.at(p), &o) {
                    Ok(found) => {
                        if let (Some(dir), false, false) = (&dir, bend > 0.0, stop) {
                            let file = format!("{dir}/{}-all-lines.svg", name.replace(' ', "-"));
                            if let Err(e) = std::fs::write(&file, found.svg(1220.0)) {
                                eprintln!("{file}: {e}");
                            }
                        }
                        write!(
                            row,
                            " {} | {} | {} |",
                            found.patches.len() + found.odd.len(),
                            found.odd.len(),
                            thin(&found, &|p| size.at(p))
                        )
                    }
                    Err(_) => write!(row, " refused | | |"),
                };
            }
            rule_rows.push(row);
        }
    }
    println!();
    println!(
        "| Outline | Lines of the field | kept | ended at a place they passed | stopped on a line | Patches | Faces that are none | Nodes on sides | Patches thinner than half a cell | Least corner | Widest corner | Time |"
    );
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for row in patch_rows {
        println!("{row}");
    }
    println!();
    println!(
        "| Outline | All lines to the wall: faces | none | thin | A line stops on the first only: faces | none | thin | A line ends at a place it passes only: faces | none | thin |"
    );
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for row in rule_rows {
        println!("{row}");
    }
}
