//! Tessellate a STEP file and print what came out.
//! `cargo run --release -p mesh-step --example tessellate -- FILE [chord_fraction]`
use mesh_step::resolution::model_size;
use mesh_step::step::read_step;
use mesh_step::tessellate::{TessOptions, tessellate};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let Some(path) = args.get(1) else {
        eprintln!("usage: tessellate FILE [chord fraction of the diagonal]");
        std::process::exit(2);
    };
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let t0 = std::time::Instant::now();
    let brep = read_step(&bytes).unwrap_or_else(|e| panic!("{path}: {e}"));
    let t1 = t0.elapsed();
    let diag = model_size(&brep);
    let mut o = TessOptions::coarse(diag);
    if let Some(f) = args.get(2).and_then(|s| s.parse::<f64>().ok()) {
        o.chord = f * diag;
    }
    let t = tessellate(&brep, &[], &o);
    let t2 = t0.elapsed() - t1;
    let volume: f64 = t
        .triangles
        .iter()
        .map(|c| {
            let [a, b, c] = c.map(|i| t.points[i]);
            a.dot(b.cross(c)) / 6.0
        })
        .sum();
    let worst = t.deviation.iter().copied().fold(0.0, f64::max);
    println!(
        "faces {} edges {} | points {} triangles {} | open edges {} | refused {} | volume {:.6e} m3 | worst centre deviation {:.3e} m (chord {:.3e}) | read {:.2?} tessellate {:.2?}",
        brep.faces.len(),
        brep.edges.len(),
        t.points.len(),
        t.triangles.len(),
        t.open_edges().len(),
        t.refused.len(),
        volume,
        worst,
        o.chord,
        t1,
        t2
    );
    for (f, why) in t.refused.iter().take(20) {
        println!("  face {f} ({}): {why}", brep.faces[*f].surface.kind());
    }
    if let Some(cell) = std::env::var("STEP_CHECK_CELL")
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
    {
        let problems = mesh_step::check::check(&brep, cell, Some(&t));
        println!("problems for cells of {cell} m: {}", problems.len());
        for p in problems.iter().take(30) {
            println!("  {} stop={} {}", p.kind.code(), p.stops_mesh, p.words());
        }
        let mut fixed = brep.clone();
        let matched = mesh_step::check::match_edges(&mut fixed);
        let t2 = tessellate(&fixed, &[], &o);
        println!(
            "matched {} edge pairs: open edges {} -> {}",
            matched.len(),
            t.open_edges().len(),
            t2.open_edges().len()
        );
    }
}
