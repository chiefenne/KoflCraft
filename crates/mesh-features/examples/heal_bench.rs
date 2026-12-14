//! Times the heal checks on a made-up torus soup (three points per
//! triangle, as an STL holds it): `cargo run --release --example
//! heal_bench -- [triangles]` (default 1,000,000).

use mesh_features::{HealOptions, check};
use std::time::Instant;

fn torus(target: usize) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
    let m = ((target as f64 / 2.0).sqrt() * 2.0) as usize;
    let n = (target / (2 * m)).max(3);
    let (big, small) = (1.0, 0.3);
    let at = |i: usize, j: usize| {
        let u = std::f64::consts::TAU * (i % m) as f64 / m as f64;
        let v = std::f64::consts::TAU * (j % n) as f64 / n as f64;
        let r = big + small * v.cos();
        [r * u.cos(), r * u.sin(), small * v.sin()]
    };
    let mut points = Vec::new();
    let mut triangles = Vec::new();
    for i in 0..m {
        for j in 0..n {
            for tri in [
                [at(i, j), at(i + 1, j), at(i + 1, j + 1)],
                [at(i, j), at(i + 1, j + 1), at(i, j + 1)],
            ] {
                let k = points.len() as u32;
                points.extend(tri);
                triangles.push([k, k + 1, k + 2]);
            }
        }
    }
    (points, triangles)
}

fn main() {
    let target: usize = std::env::args()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(1_000_000);
    let (p, t) = torus(target);
    println!("{} triangles, {} points", t.len(), p.len());
    for intersections in [false, true] {
        let start = Instant::now();
        let last = std::sync::Mutex::new(0.0f64);
        let progress = |share: f64| {
            if std::env::var_os("HEAL_STAGES").is_some() {
                let now = start.elapsed().as_secs_f64();
                let mut l = last.lock().expect("lock");
                println!("  {share:.2}: +{:.3} s", now - *l);
                *l = now;
            }
        };
        let o = HealOptions {
            self_intersections: intersections,
            control: mesh_features::Control {
                cancel: None,
                progress: Some(&progress),
            },
            ..HealOptions::default()
        };
        let r = check(&p, &t, &o).expect("check");
        println!(
            "self_intersections {intersections}: {:.3} s, {} items",
            start.elapsed().as_secs_f64(),
            r.len()
        );
    }

    // repairs
    let t0 = Instant::now();
    let w = mesh_features::weld(&p, &t, 1e-9);
    println!(
        "weld: {:.3} s ({} points left)",
        t0.elapsed().as_secs_f64(),
        w.points.len()
    );
    let some: Vec<u32> = (0..w.triangles.len() as u32).step_by(10).collect();
    let t0 = Instant::now();
    let _ = mesh_features::remove(&w.points, &w.triangles, &some).expect("remove");
    println!("remove 10 %: {:.3} s", t0.elapsed().as_secs_f64());
    let t0 = Instant::now();
    let _ = mesh_features::flip(&w.points, &w.triangles, &some).expect("flip");
    println!("flip 10 %: {:.3} s", t0.elapsed().as_secs_f64());
    // a hole of 1,000 border points: a sphere of 1,000 segments, cap cut
    let (sp, st) = mesh_features::fixtures::uv_sphere(40, 1000);
    let st: Vec<[u32; 3]> = st
        .into_iter()
        .filter(|tri| tri.iter().map(|&v| sp[v as usize][2]).sum::<f64>() / 3.0 < 0.99)
        .collect();
    let report = check(&sp, &st, &HealOptions::default()).expect("check");
    let hole = &report.holes[0];
    for fill in [mesh_features::Fill::Flat, mesh_features::Fill::Smooth] {
        let t0 = Instant::now();
        let r = mesh_features::fill_hole(&sp, &st, &hole.points, fill).expect("fill");
        println!(
            "fill {:?} hole of {} points: {:.3} s, {} new triangles",
            fill,
            hole.points.len(),
            t0.elapsed().as_secs_f64(),
            r.triangles.len() - st.len()
        );
    }
    // two crossing spheres, cut into their union
    let (mut cp, mut ct) = mesh_features::fixtures::uv_sphere(250, 500);
    let (q, s) = mesh_features::fixtures::uv_sphere(250, 500);
    let n = cp.len() as u32;
    cp.extend(q.iter().map(|x| [x[0] + 0.8, x[1] + 0.13, x[2] + 0.07]));
    ct.extend(s.into_iter().map(|tri| tri.map(|v| v + n)));
    let t0 = Instant::now();
    let (r, places) =
        mesh_features::repair_intersections(&cp, &ct, &HealOptions::default()).expect("repair");
    println!(
        "repair_intersections, two spheres of {} triangles: {:.3} s, {} places {:?}, {} triangles after",
        ct.len() / 2,
        t0.elapsed().as_secs_f64(),
        places.len(),
        places.iter().map(|p| p.fix).collect::<Vec<_>>(),
        r.triangles.len()
    );
    // gap width per triangle on the welded torus (closed), and again
    // after a local move
    let surface =
        mesh_features::Surface::new(w.points.clone(), w.triangles.clone()).expect("surface");
    let o = mesh_features::GapOptions {
        reach: 0.7,
        ..mesh_features::GapOptions::default()
    };
    let t0 = Instant::now();
    let mut g = mesh_features::GapWidth::new(&surface, &o, mesh_features::Control::default())
        .expect("gap width");
    println!(
        "gap width, {} triangles: {:.3} s",
        surface.triangles.len(),
        t0.elapsed().as_secs_f64()
    );
    let mut moved_surface = surface.clone();
    let moved: Vec<u32> = (0..200u32).collect();
    for &p in &moved {
        moved_surface.points[p as usize][2] += 1e-4;
    }
    let o2 = mesh_features::GapOptions { reach: 0.01, ..o };
    g.options = o2;
    let t0 = Instant::now();
    g.update(&moved_surface, &moved);
    println!(
        "gap width again after moving 200 points (reach 0.01): {:.3} s",
        t0.elapsed().as_secs_f64()
    );
}
