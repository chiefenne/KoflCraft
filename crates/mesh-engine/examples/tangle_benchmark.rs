//! CORE-09 / ALG-16 benchmark of the tangle check
//! (research/tangled-cells.md).
//!
//! The cells of a solver mesh judged three ways:
//!
//! * `star-shaped rule`: every fan triangle of the cell faces its
//!   centroid, the classical rule. Cheap, but it also fails cells that
//!   are sound.
//! * `pairwise check`: the method (`mesh_algorithms::tangle`). Of the
//!   cells that fail the rule, those of which two fan triangles pass
//!   through each other.
//! * `self-overlap`: the reference. The overlap operator of MOT-14 hands
//!   the mesh over to itself with no cell taken as unchanged; a cell is
//!   sound exactly when its overlap with itself is its volume and its row
//!   adds up to its volume.
//!
//! Printed: the cells each way names, the time, and whether the pairwise
//! check and the reference name the same cells. The last line starts
//! with `result:` and is the one a script reads.
//!
//! Run: `cargo run --release -p mesh-engine --example tangle_benchmark -- MESH.vtkhdf`
//! (the `foehncraft.vtkhdf` of a `kofl mesh` bundle).

use std::time::Instant;

use mesh_algorithms::overlap::{Options, TetSoup, overlap};
use mesh_algorithms::tangle::Shell;
use mesh_io::motion::read_mesh;

fn main() -> Result<(), String> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: tangle_benchmark MESH.vtkhdf")?;
    let data = std::fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
    let mesh = read_mesh(&data).map_err(|e| e.to_string())?.mesh;
    let count = mesh.cell_count();
    println!("{path}: {count} cells");

    // the classical rule
    let started = Instant::now();
    let list = mesh.cell_face_list();
    let measures = mesh.cell_volumes();
    let mut shell = Shell::default();
    let mut rings: Vec<Vec<usize>> = Vec::new();
    let mut not_star = 0usize;
    for (c, measure) in measures.iter().enumerate() {
        rings.clear();
        for (f, out) in list.cell(c) {
            let mut ring = mesh.face(f).to_vec();
            if !out {
                ring.reverse();
            }
            rings.push(ring);
        }
        shell.load(&mesh.points, rings.iter().map(Vec::as_slice));
        if shell.turned_from(measure.1) > 0 {
            not_star += 1;
        }
    }
    let rule_seconds = started.elapsed().as_secs_f64();

    // the method
    let started = Instant::now();
    let tangled = mesh.tangled_cells();
    let check_seconds = started.elapsed().as_secs_f64();

    // the reference
    let started = Instant::now();
    let faces = mesh.cell_faces();
    let face_rings: Vec<&[usize]> = (0..mesh.face_count()).map(|f| mesh.face(f)).collect();
    let soup = TetSoup::new(&mesh.points, &face_rings, &faces)?;
    let rows: Vec<usize> = (0..count).collect();
    let options = Options {
        // keep every pair, also the negative ones a tangled cell gives
        drop: -1.0,
        ..Options::default()
    };
    let (pairs, _) = overlap(&soup, &soup, &rows, &vec![true; count], options);
    let mut off = Vec::new();
    for (&c, row) in rows.iter().zip(&pairs) {
        let volume = soup.volume(c);
        let sum: f64 = row.iter().map(|pair| pair.volume).sum();
        let itself = row
            .iter()
            .find(|pair| pair.cell == c)
            .map_or(0.0, |pair| pair.volume);
        if ((sum - volume) / volume).abs() > 1e-9 || ((itself - volume) / volume).abs() > 1e-9 {
            off.push(c);
        }
    }
    let overlap_seconds = started.elapsed().as_secs_f64();

    println!("star-shaped rule  {not_star:>7} cells fail      {rule_seconds:>7.2} s");
    println!(
        "pairwise check    {:>7} cells tangled   {check_seconds:>7.2} s",
        tangled.len()
    );
    println!(
        "self-overlap      {:>7} cells off       {overlap_seconds:>7.2} s",
        off.len()
    );
    let same = tangled == off;
    println!(
        "result: cells {count} rule {not_star} tangled {} reference {} same {}",
        tangled.len(),
        off.len(),
        if same { "yes" } else { "no" }
    );
    if !same {
        let only = |a: &[usize], b: &[usize]| -> Vec<usize> {
            a.iter()
                .copied()
                .filter(|c| !b.contains(c))
                .take(10)
                .collect()
        };
        println!(
            "only the pairwise check: {:?}; only the reference: {:?}",
            only(&tangled, &off),
            only(&off, &tangled)
        );
    }
    Ok(())
}
