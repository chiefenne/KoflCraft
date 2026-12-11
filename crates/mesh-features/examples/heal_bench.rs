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
}
