//! Tessellate a STEP file and print what came out.
//! `cargo run --release -p mesh-step --example tessellate -- FILE [chord_fraction]`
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
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for e in &brep.edges {
        for p in e.ends {
            for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[k] = lo[k].min(c);
                hi[k] = hi[k].max(c);
            }
        }
    }
    let diag = ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2)).sqrt();
    let mut o = TessOptions::coarse(diag);
    if let Some(f) = args.get(2).and_then(|s| s.parse::<f64>().ok()) {
        o.chord = f * diag;
    }
    let t = tessellate(&brep, &[], &o);
    let t2 = t0.elapsed() - t1;
    let worst = t.deviation.iter().copied().fold(0.0, f64::max);
    println!(
        "faces {} edges {} | points {} triangles {} | open edges {} | refused {} | worst centre deviation {:.3e} m (chord {:.3e}) | read {:.2?} tessellate {:.2?}",
        brep.faces.len(),
        brep.edges.len(),
        t.points.len(),
        t.triangles.len(),
        t.open_edges().len(),
        t.refused.len(),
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
