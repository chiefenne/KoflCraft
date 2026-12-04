//! MOT-14 / ALG-16 benchmark of the overlap of two polyhedral meshes
//! (research/motion-polyhedral-overlap.md).
//!
//! The same pairs of meshes handed over two ways: `exact`, the method
//! (tetrahedra clipped with exact side decisions on input points), and
//! `floating point`, the classical clipping whose side decisions are the
//! signs of rounded determinants of computed coordinates. Three pairs of
//! meshes of one domain:
//!
//! * `layers`: the same columns of prisms with two layerings, the event
//!   of a motion bundle of stage KE0. Every side face of the one mesh
//!   lies in a side face of the other, and the overlaps are known in
//!   closed form (cross-section times common height).
//! * `sections`: two cross-sections between the same walls and two
//!   layerings. Only the walls and the two ends coincide.
//! * `warped`: hexahedra with warped faces in a cube, two resolutions.
//!
//! Printed per pair and method: the clipped bodies that did not close,
//! the three closure measures of the format page (rows, columns,
//! moments), for `layers` the largest difference to the closed form, and
//! the time.
//!
//! Run: `cargo run --release -p mesh-engine --example overlap_benchmark [-- --large]`

use std::time::Instant;

use mesh_algorithms::overlap::{Options, Pair, Stats, TetSoup, overlap};
use mesh_core::geometry::Vec3;

/// Pseudo-random numbers in 0..1, the same on every machine.
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A structured mesh of hexahedra with shared faces: `n` cells along each
/// axis, points where `position` puts them.
fn grid(n: [usize; 3], position: &mut dyn FnMut([usize; 3]) -> Vec3) -> TetSoup {
    let m = [n[0] + 1, n[1] + 1, n[2] + 1];
    let id = |q: [usize; 3]| q[0] + m[0] * (q[1] + m[1] * q[2]);
    let mut points = Vec::with_capacity(m[0] * m[1] * m[2]);
    for k in 0..m[2] {
        for j in 0..m[1] {
            for i in 0..m[0] {
                points.push(position([i, j, k]));
            }
        }
    }
    // the faces by their normal axis
    let mut rings: Vec<Vec<usize>> = Vec::new();
    let mut face = vec![[usize::MAX; 3]; m[0] * m[1] * m[2]];
    for axis in 0..3 {
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        for qa in 0..m[axis] {
            for qc in 0..n[c] {
                for qb in 0..n[b] {
                    let at = |db: usize, dc: usize| {
                        let mut q = [0; 3];
                        q[axis] = qa;
                        q[b] = qb + db;
                        q[c] = qc + dc;
                        id(q)
                    };
                    let mut q = [0; 3];
                    q[axis] = qa;
                    q[b] = qb;
                    q[c] = qc;
                    face[id(q)][axis] = rings.len();
                    rings.push(vec![at(0, 0), at(1, 0), at(1, 1), at(0, 1)]);
                }
            }
        }
    }
    let mut cells = Vec::with_capacity(n[0] * n[1] * n[2]);
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let mut faces = Vec::with_capacity(6);
                for axis in 0..3 {
                    for (side, out) in [(0, false), (1, true)] {
                        let mut q = [i, j, k];
                        q[axis] += side;
                        faces.push((face[id(q)][axis], out));
                    }
                }
                cells.push(faces);
            }
        }
    }
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    match TetSoup::new(&points, &rings, &cells) {
        Ok(soup) => soup,
        Err(e) => {
            eprintln!("the benchmark mesh is not valid: {e}");
            std::process::exit(1);
        }
    }
}

/// The corners of the cross-section: a quadrilateral with no two sides
/// parallel to an axis.
const OUTLINE: [(f64, f64); 4] = [(0.0, 0.0), (1.0, 0.1), (1.2, 0.9), (0.1, 1.1)];
/// Its area.
const AREA: f64 = 1.045;

/// Prisms along z over an `n` by `n` grid of the cross-section with
/// `layers` layers; inner points of the cross-section are moved by up to
/// `warp` of a cell.
fn prisms(n: usize, layers: usize, warp: f64, seed: u64) -> TetSoup {
    let mut random = Random(seed);
    let mut section = Vec::with_capacity((n + 1) * (n + 1));
    for j in 0..=n {
        for i in 0..=n {
            let (mut u, mut v) = (i as f64 / n as f64, j as f64 / n as f64);
            let (du, dv) = (random.next() - 0.5, random.next() - 0.5);
            if i > 0 && i < n && j > 0 && j < n {
                u += 2.0 * warp * du / n as f64;
                v += 2.0 * warp * dv / n as f64;
            }
            let [a, b, c, d] = OUTLINE;
            let x = (1.0 - u) * (1.0 - v) * a.0
                + u * (1.0 - v) * b.0
                + u * v * c.0
                + (1.0 - u) * v * d.0;
            let y = (1.0 - u) * (1.0 - v) * a.1
                + u * (1.0 - v) * b.1
                + u * v * c.1
                + (1.0 - u) * v * d.1;
            section.push((x, y));
        }
    }
    grid([n, n, layers], &mut |q| {
        let (x, y) = section[q[0] + (n + 1) * q[1]];
        Vec3::new(x, y, q[2] as f64 / layers as f64)
    })
}

/// The unit cube as `n`³ hexahedra whose inner points are moved by up to
/// `warp` of a cell, so their faces are not flat.
fn warped(n: usize, warp: f64, seed: u64) -> TetSoup {
    let mut random = Random(seed);
    grid([n, n, n], &mut |q| {
        let mut p = q.map(|c| c as f64 / n as f64);
        for (x, c) in p.iter_mut().zip(q) {
            let d = (random.next() - 0.5) * 2.0 * warp / n as f64;
            if c > 0 && c < n {
                *x += d;
            }
        }
        Vec3::new(p[0], p[1], p[2])
    })
}

/// Rows, columns and moments of the format page, section 6.
fn closure(new: &TetSoup, old: &TetSoup, rows: &[Vec<Pair>]) -> [f64; 3] {
    let mut handed = vec![0.0; old.cell_count()];
    let mut moment = vec![Vec3::ZERO; old.cell_count()];
    let mut worst = [0.0f64; 3];
    for (j, row) in rows.iter().enumerate() {
        let mut sum = 0.0;
        for pair in row {
            sum += pair.volume;
            handed[pair.cell] += pair.volume;
            moment[pair.cell] = moment[pair.cell] + pair.centroid * pair.volume;
        }
        worst[0] = worst[0].max((sum - new.volume(j)).abs() / new.volume(j));
    }
    for i in 0..old.cell_count() {
        let volume = old.volume(i);
        worst[1] = worst[1].max((handed[i] - volume).abs() / volume);
        let miss = (moment[i] - old.centroid(i) * volume).length();
        worst[2] = worst[2].max(miss / (volume * volume.cbrt()));
    }
    worst
}

/// One pair of meshes with both methods; `layers` gives the two layer
/// counts when the overlaps are known in closed form.
fn run(name: &str, old: &TetSoup, new: &TetSoup, layers: Option<(usize, usize, usize)>) {
    println!(
        "\n{name}: {} old cells ({} tetrahedra), {} new cells ({} tetrahedra)",
        old.cell_count(),
        old.tet_count(),
        new.cell_count(),
        new.tet_count()
    );
    println!(
        "{:<15} {:>9} {:>7} {:>9} {:>9} {:>9} {:>11} {:>10} {:>11} {:>8}",
        "method",
        "pairs",
        "open",
        "rows",
        "columns",
        "moments",
        "closed form",
        "clipped",
        "exact dets",
        "seconds"
    );
    let cells: Vec<usize> = (0..new.cell_count()).collect();
    let active = vec![true; old.cell_count()];
    for (label, exact) in [("exact", true), ("floating point", false)] {
        let options = Options {
            exact,
            ..Options::default()
        };
        let start = Instant::now();
        let (rows, stats): (Vec<Vec<Pair>>, Stats) = overlap(new, old, &cells, &active, options);
        let seconds = start.elapsed().as_secs_f64();
        let worst = closure(new, old, &rows);
        let against = match layers {
            Some((section, la, lb)) => {
                // cell = column + section * layer; the area of a column is
                // its volume over its height
                let mut miss = 0.0f64;
                let mut found = vec![0.0f64; new.cell_count()];
                for (j, row) in rows.iter().enumerate() {
                    let (column, kb) = (j % section, j / section);
                    let area = new.volume(j) * lb as f64;
                    for pair in row {
                        let (other, ka) = (pair.cell % section, pair.cell / section);
                        let (a0, a1) = (ka as f64 / la as f64, (ka + 1) as f64 / la as f64);
                        let (b0, b1) = (kb as f64 / lb as f64, (kb + 1) as f64 / lb as f64);
                        let common = (a1.min(b1) - a0.max(b0)).max(0.0);
                        let want = if other == column { area * common } else { 0.0 };
                        miss = miss.max((pair.volume - want).abs() / new.volume(j));
                        found[j] += want;
                    }
                }
                // an overlap the method did not find at all
                for (j, sum) in found.iter().enumerate() {
                    miss = miss.max((sum - new.volume(j)).abs() / new.volume(j));
                }
                format!("{miss:.1e}")
            }
            None => "-".to_string(),
        };
        let pairs: usize = rows.iter().map(Vec::len).sum();
        println!(
            "{label:<15} {pairs:>9} {:>7} {:>9.1e} {:>9.1e} {:>9.1e} {against:>11} {:>10} {:>11} {seconds:>8.2}",
            stats.inconsistent,
            worst[0],
            worst[1],
            worst[2],
            stats.tet_pairs,
            stats.exact_evaluations
        );
    }
}

fn main() {
    let large = std::env::args().any(|a| a == "--large");
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    println!("overlap of two meshes of one domain, {threads} threads");
    println!("cross-section area {AREA} (the sum of the cells is checked by the closure)");

    // the event of a KE0 bundle: the same columns, 6 layers become 9
    let n = if large { 24 } else { 8 };
    let (old, new) = (prisms(n, 6, 0.3, 1), prisms(n, 9, 0.3, 1));
    run("layers", &old, &new, Some((n * n, 6, 9)));

    // another cross-section between the same walls
    let (old, new) = (prisms(n, 6, 0.3, 1), prisms(n + n / 4, 9, 0.3, 2));
    run("sections", &old, &new, None);

    // warped faces, general position inside
    let m = if large { 20 } else { 8 };
    let (old, new) = (warped(m, 0.3, 3), warped(m + m / 4, 0.3, 4));
    run("warped", &old, &new, None);
}
