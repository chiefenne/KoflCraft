//! Join the bodies of a STEP file and print what touches what.
//! `cargo run --release -p mesh-step --example assembly -- FILE [coarse|normal|fine] [OUT.vtk]`
//!
//! With `OUT.vtk` the triangles are written for a viewer, each with what
//! lies behind it and in front of it, and its CAD face (`face`; `behind`, `front`: the body's
//! number, −1 − the space's number for a space, −100 for the outside).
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
    if let Some(out) = args.get(3) {
        let code = |s: Side| match s {
            Side::Body(b) => b as i64,
            Side::Space(k) => -1 - k as i64,
            Side::Outside => -100,
        };
        let mut text =
            String::from("# vtk DataFile Version 3.0\njoined bodies\nASCII\nDATASET POLYDATA\n");
        text += &format!("POINTS {} double\n", mesh.points.len());
        for p in &mesh.points {
            text += &format!("{} {} {}\n", p.x, p.y, p.z);
        }
        text += &format!(
            "POLYGONS {} {}\n",
            mesh.triangles.len(),
            4 * mesh.triangles.len()
        );
        for t in &mesh.triangles {
            text += &format!("3 {} {} {}\n", t[0], t[1], t[2]);
        }
        text += &format!("CELL_DATA {}\n", mesh.triangles.len());
        for (name, k) in [("behind", 0), ("front", 1)] {
            text += &format!("SCALARS {name} int 1\nLOOKUP_TABLE default\n");
            for &f in &mesh.face_of {
                text += &format!("{}\n", code(sides.of_face[f][k]));
            }
        }
        text += "SCALARS face int 1\nLOOKUP_TABLE default\n";
        for &f in &mesh.face_of {
            text += &format!("{f}\n");
        }
        std::fs::write(out, text).unwrap_or_else(|e| panic!("{out}: {e}"));
    }
    for (f, why) in &mesh.refused {
        println!("refused face {f}: {why}");
    }
    for p in joined.problems.iter().chain(&sides.problems) {
        println!("problem: {p}");
    }
}
