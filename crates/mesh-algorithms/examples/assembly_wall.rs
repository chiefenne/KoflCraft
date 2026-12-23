//! The surface mesh of a STEP assembly, every shared face meshed once:
//! `assembly_wall FILE EDGE [OUT.vtk]` (EDGE: the edge length as a share
//! of the model's size, such as 0.01). Prints the classes of walls and
//! the check of the mesh; OUT.vtk gets the triangles with their class and
//! what lies behind and in front of them.

use std::fmt::Write as _;
use std::time::Instant;

use mesh_algorithms::assembly_wall::assembly_wall;
use mesh_algorithms::remesh::RemeshOptions;
use mesh_step::assembly::{Side, assemble};
use mesh_step::resolution::{Preset, Resolution, model_size};
use mesh_step::step::read_step;

fn number(side: Side) -> i64 {
    match side {
        Side::Body(b) => b as i64,
        Side::Space(s) => -1 - s as i64,
        Side::Outside => -100,
    }
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let (Some(file), Some(edge)) = (args.get(1), args.get(2)) else {
        return Err("usage: assembly_wall FILE EDGE [OUT.vtk]".into());
    };
    let share: f64 = edge.parse().map_err(|_| "EDGE is not a number")?;
    let bytes = std::fs::read(file).map_err(|e| e.to_string())?;
    let model = read_step(&bytes).map_err(|e| format!("{e:?}"))?;
    let start = Instant::now();
    let joined = assemble(&model);
    let size = model_size(&joined.brep);
    let tess = Resolution::from(Preset::Normal).options(size)?;
    let h = share * size;
    let opts = RemeshOptions {
        tolerance: 0.05 * h,
        min_size: 0.25 * h,
        max_size: h,
        ..RemeshOptions::default()
    };
    let wall = assembly_wall(&joined, &tess, opts)?;
    println!(
        "{} triangles, {} points, {:.1} s; edges {:.3e} to {:.3e} m, off the faces by at most {:.2e} m",
        wall.triangles.len(),
        wall.vertices.len(),
        start.elapsed().as_secs_f64(),
        wall.stats.min_edge,
        wall.stats.max_edge,
        wall.stats.max_deviation,
    );
    println!("{:?}", wall.stats);
    for (c, class) in wall.classes.iter().enumerate() {
        println!(
            "class {c}: {:?} | {:?}{}: {} faces, {:.4e} m2",
            class.behind,
            class.front,
            class.cap.map_or(String::new(), |b| format!(
                " (cap {})",
                joined.brep.bodies[b].name
            )),
            class.faces.len(),
            class.area
        );
    }
    let check = wall.check();
    println!(
        "open edges {}, shared edges {}, double triangles {}, unclosed {:?}",
        check.open_edges, check.shared_edges, check.double_triangles, check.unclosed
    );
    for (b, v) in check.body_volume.iter().enumerate() {
        let exact = wall.sides.body_volume[b];
        if exact > 0.0 {
            println!(
                "body {b} {}: {v:.6e} m3 ({:+.3} %)",
                joined.brep.bodies[b].name,
                100.0 * (v / exact - 1.0)
            );
        }
    }
    for (s, v) in check.space_volume.iter().enumerate() {
        let exact = wall.sides.spaces[s].volume;
        println!(
            "space {s}: {v:.6e} m3 ({:+.3} %)",
            100.0 * (v / exact - 1.0)
        );
    }
    if let Some(out) = args.get(3) {
        let mut s =
            String::from("# vtk DataFile Version 3.0\nassembly wall\nASCII\nDATASET POLYDATA\n");
        let _ = writeln!(s, "POINTS {} double", wall.vertices.len());
        for p in &wall.vertices {
            let _ = writeln!(s, "{} {} {}", p.x, p.y, p.z);
        }
        let _ = writeln!(
            s,
            "POLYGONS {} {}",
            wall.triangles.len(),
            4 * wall.triangles.len()
        );
        for t in &wall.triangles {
            let _ = writeln!(s, "3 {} {} {}", t[0], t[1], t[2]);
        }
        let _ = writeln!(s, "CELL_DATA {}", wall.triangles.len());
        for (name, f) in [
            ("class", &(|c: usize| c as i64) as &dyn Fn(usize) -> i64),
            ("behind", &|c: usize| number(wall.classes[c].behind)),
            ("front", &|c: usize| number(wall.classes[c].front)),
        ] {
            let _ = writeln!(s, "SCALARS {name} int 1\nLOOKUP_TABLE default");
            for &c in &wall.class {
                let _ = writeln!(s, "{}", f(c));
            }
        }
        std::fs::write(out, s).map_err(|e| e.to_string())?;
    }
    Ok(())
}
