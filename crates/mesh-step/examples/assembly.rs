//! Join the bodies of a STEP file and print what touches what.
//! `cargo run --release -p mesh-step --example assembly -- FILE`
use mesh_step::assembly::{Side, assemble};
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::read_step;
use mesh_step::tessellate::tessellate;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let Some(path) = args.get(1) else {
        eprintln!("usage: assembly FILE");
        std::process::exit(2);
    };
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let model = read_step(&bytes).unwrap_or_else(|e| panic!("{path}: {e}"));
    let t0 = std::time::Instant::now();
    let joined = assemble(&model);
    let t1 = t0.elapsed();
    let preset = match args.get(2).map(String::as_str) {
        Some("coarse") => Preset::Coarse,
        Some("fine") => Preset::Fine,
        _ => Preset::Normal,
    };
    let o = Resolution::from(preset)
        .options(model_size(&joined.brep))
        .unwrap_or_else(|e| panic!("{e}"));
    let mesh = tessellate(&joined.brep, &[], &o);
    let sides = joined.sides(&mesh);
    println!(
        "faces {} -> {} | edges {} -> {} | triangles {} | refused {} | join {:.2?} all {:.2?}",
        model.faces.len(),
        joined.brep.faces.len(),
        model.edges.len(),
        joined.brep.edges.len(),
        mesh.triangles.len(),
        mesh.refused.len(),
        t1,
        t0.elapsed()
    );
    let name = |b: usize| joined.brep.bodies[b].name.as_str();
    for (b, v) in sides.body_volume.iter().enumerate() {
        println!("body {:22} volume {:.6e} m3", name(b), v);
    }
    for c in &sides.contacts {
        println!(
            "contact {:22} {:22} area {:.6e} m2 in {} faces",
            name(c.bodies[0]),
            name(c.bodies[1]),
            c.area,
            c.faces.len()
        );
    }
    for (k, s) in sides.spaces.iter().enumerate() {
        println!(
            "space {k}: volume {:.6e} m3, {} faces, bodies [{}], caps [{}]",
            s.volume,
            s.faces.len(),
            s.bodies
                .iter()
                .map(|&b| name(b))
                .collect::<Vec<_>>()
                .join(", "),
            s.caps
                .iter()
                .map(|&b| name(b))
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    let outside = sides
        .of_face
        .iter()
        .filter(|s| s.contains(&Side::Outside))
        .count();
    println!("faces at the outside: {outside}");
    for (f, why) in &mesh.refused {
        println!("refused face {f}: {why}");
    }
    for p in joined.problems.iter().chain(&sides.problems) {
        println!("problem: {p}");
    }
}
