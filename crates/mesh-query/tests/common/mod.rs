//! Shapes and points for the tests.
#![allow(dead_code)]

use mesh_query::Triangle;
use std::f64::consts::PI;

/// Icosphere of radius `r` about `c`, `levels` subdivisions, outward.
pub fn icosphere(c: [f64; 3], r: f64, levels: usize) -> Vec<Triangle> {
    let t = (1.0 + 5f64.sqrt()) / 2.0;
    let mut v: Vec<[f64; 3]> = vec![
        [-1.0, t, 0.0],
        [1.0, t, 0.0],
        [-1.0, -t, 0.0],
        [1.0, -t, 0.0],
        [0.0, -1.0, t],
        [0.0, 1.0, t],
        [0.0, -1.0, -t],
        [0.0, 1.0, -t],
        [t, 0.0, -1.0],
        [t, 0.0, 1.0],
        [-t, 0.0, -1.0],
        [-t, 0.0, 1.0],
    ];
    let mut f: Vec<[usize; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    let unit = |p: [f64; 3]| {
        let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        p.map(|x| x / n)
    };
    for p in v.iter_mut() {
        *p = unit(*p);
    }
    for _ in 0..levels {
        let mut mid = std::collections::HashMap::new();
        let mut nf = Vec::with_capacity(4 * f.len());
        for tri in &f {
            let mut m = [0usize; 3];
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let key = (a.min(b), a.max(b));
                m[k] = *mid.entry(key).or_insert_with(|| {
                    let p = [0, 1, 2].map(|d| 0.5 * (v[a][d] + v[b][d]));
                    v.push(unit(p));
                    v.len() - 1
                });
            }
            nf.push([tri[0], m[0], m[2]]);
            nf.push([tri[1], m[1], m[0]]);
            nf.push([tri[2], m[2], m[1]]);
            nf.push([m[0], m[1], m[2]]);
        }
        f = nf;
    }
    f.iter()
        .map(|tri| tri.map(|i| [0, 1, 2].map(|d| c[d] + r * v[i][d])))
        .collect()
}

/// Torus about the z axis, radii `big` and `small`, `n` by `m` quads.
pub fn torus(big: f64, small: f64, n: usize, m: usize) -> Vec<Triangle> {
    let p = |i: usize, j: usize| {
        let u = 2.0 * PI * (i % n) as f64 / n as f64;
        let v = 2.0 * PI * (j % m) as f64 / m as f64;
        [
            (big + small * v.cos()) * u.cos(),
            (big + small * v.cos()) * u.sin(),
            small * v.sin(),
        ]
    };
    let mut out = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let (a, b, c, d) = (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1));
            out.push([a, b, c]);
            out.push([a, c, d]);
        }
    }
    out
}

/// Unit cube [0, 1]³, two triangles per side, outward.
pub fn cube() -> Vec<Triangle> {
    let v = |i: usize| [(i & 1) as f64, (i >> 1 & 1) as f64, (i >> 2 & 1) as f64];
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut out = Vec::new();
    for q in quads {
        out.push([v(q[0]), v(q[1]), v(q[2])]);
        out.push([v(q[0]), v(q[2]), v(q[3])]);
    }
    out
}

/// Deterministic points in a box (a simple linear congruential sequence).
pub fn points(n: usize, lo: f64, hi: f64) -> Vec<[f64; 3]> {
    let mut s: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut next = || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        lo + (hi - lo) * ((s >> 11) as f64 / (1u64 << 53) as f64)
    };
    (0..n).map(|_| [next(), next(), next()]).collect()
}

/// A whole number from a key, spread evenly (SplitMix64, Steele et al.
/// 2014).
pub fn keyed(key: [u64; 4]) -> u64 {
    let mut h = 0u64;
    for k in key {
        h = (h ^ k).wrapping_add(0x9e37_79b9_7f4a_7c15);
        h = (h ^ (h >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        h = (h ^ (h >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        h ^= h >> 31;
    }
    h
}

/// The triangles turned about an oblique axis, so that none lies in a
/// coordinate plane.
pub fn turned(tris: &[Triangle]) -> Vec<Triangle> {
    let (s, c) = 0.7f64.sin_cos();
    let (s2, c2) = 0.4f64.sin_cos();
    tris.iter()
        .map(|t| {
            t.map(|[x, y, z]| {
                let (x, y) = (c * x - s * y, s * x + c * y);
                [x, c2 * y - s2 * z, s2 * y + c2 * z]
            })
        })
        .collect()
}
