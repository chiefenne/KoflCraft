//! Scratch trial of the 2D mesher.
use mesh_algorithms::mesh2d::size::SizeOptions;
use mesh_algorithms::mesh2d::*;

fn channel() -> Outline {
    let l = |a, b| Curve::line(a, b);
    let mut outer = vec![
        (l([800.0, -900.0], [800.0, -121.8847]), 0),
        (Curve::arc([750.0, -121.8847], [800.0, -121.8847], [783.3333, -84.6169], true), 0),
        (Curve::arc([300.0, -625.0], [783.3333, -84.6169], [300.0, 100.0], true), 0),
        (l([300.0, 100.0], [0.0, 100.0]), 0),
        (l([0.0, 100.0], [0.0, 0.0]), 1),
        (l([0.0, 0.0], [300.0, 0.0]), 0),
        (Curve::arc([300.0, -100.0], [300.0, 0.0], [400.0, -100.0], false), 0),
        (l([400.0, -100.0], [400.0, -900.0]), 0),
        (l([400.0, -900.0], [800.0, -900.0]), 2),
    ];
    // close exactly
    let n = outer.len();
    for i in 0..n {
        let s = outer[(i + 1) % n].0.start();
        if let Curve::Line { b, .. } = &mut outer[i].0 {
            *b = s;
        }
    }
    let mut loops = vec![Loop {
        edges: outer.into_iter().map(|(curve, boundary)| Edge { curve, boundary }).collect(),
    }];
    for i in 0..5 {
        let x = 50.0 * i as f64;
        let (cn, ct) = ([460.0 + x, -55.0], [476.1639 + x, -96.9968]);
        // common tangents of the two circles, the vane between
        let d = [ct[0] - cn[0], ct[1] - cn[1]];
        let len = (d[0] * d[0] + d[1] * d[1]).sqrt();
        let a = ((10.0f64 - 3.0) / len).acos();
        let base = d[1].atan2(d[0]);
        let p = |c: [f64; 2], r: f64, w: f64| [c[0] + r * w.cos(), c[1] + r * w.sin()];
        let (n1, n2) = (p(cn, 10.0, base + a), p(cn, 10.0, base - a));
        let (t1, t2) = (p(ct, 3.0, base + a), p(ct, 3.0, base - a));
        let edges = vec![
            Curve::arc(cn, n1, n2, true),
            l(n2, t2),
            Curve::arc(ct, t2, t1, true),
            l(t1, n1),
        ];
        loops.push(Loop {
            edges: edges.into_iter().map(|curve| Edge { curve, boundary: 3 + i }).collect(),
        });
    }
    Outline { loops }
}


fn ring(points: &[[f64; 2]], boundary: &[usize]) -> Loop {
    let n = points.len();
    Loop {
        edges: (0..n)
            .map(|i| Edge { curve: Curve::line(points[i], points[(i + 1) % n]), boundary: boundary[i % boundary.len()] })
            .collect(),
    }
}

fn circle(c: [f64; 2], r: f64, boundary: usize) -> Loop {
    let a = [c[0] + r, c[1]];
    let b = [c[0] - r, c[1]];
    Loop {
        edges: vec![
            Edge { curve: Curve::arc(c, a, b, true), boundary },
            Edge { curve: Curve::arc(c, b, a, true), boundary },
        ],
    }
}

fn naca(chord: f64, at: [f64; 2], angle: f64, boundary: usize) -> Loop {
    let y = |x: f64| 0.6 * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4));
    let n = 400;
    let place = |x: f64, y: f64| {
        let (s, c) = angle.sin_cos();
        [at[0] + chord * (x * c + y * s), at[1] + chord * (-x * s + y * c)]
    };
    // upper from the tail to the nose, lower back: counter-clockwise
    let mut upper = Vec::new();
    let mut lower = Vec::new();
    for i in 0..=n {
        let b = std::f64::consts::PI * i as f64 / n as f64;
        let x = 0.5 * (1.0 + b.cos());
        upper.push(place(x, y(x)));
        lower.push(place(1.0 - x, -y(1.0 - x)));
    }
    lower[n] = upper[0];
    lower[0] = upper[n];
    Loop {
        edges: vec![
            Edge { curve: Curve::smooth(upper).unwrap(), boundary },
            Edge { curve: Curve::smooth(lower).unwrap(), boundary },
        ],
    }
}

struct Case {
    name: &'static str,
    outline: Outline,
    options: Options,
    names: Vec<&'static str>,
    windows: Vec<([f64; 2], [f64; 2])>,
}

fn opts(max: f64, min: f64, layers: Vec<Option<LayerSpec>>) -> Options {
    Options {
        size: SizeOptions { max, min, per_circle: 32.0, across_gap: 8.0, growth: 1.2, zones: vec![] },
        layers,
        fan_above: 60f64.to_radians(),
        smoothing: std::env::var("SM").ok().and_then(|s| s.parse().ok()).unwrap_or(3),
    }
}

fn cases() -> Vec<Case> {
    let w = |first: f64| Some(LayerSpec { first, growth: 1.2, count: 8 });
    let mut v = Vec::new();
    v.push(Case {
        name: "channel",
        outline: channel(),
        options: opts(16.0, 0.3, vec![w(0.5), None, None, w(0.5), w(0.5), w(0.5), w(0.5), w(0.5)]),
        names: vec!["walls", "inlet", "outlet", "vane_1", "vane_2", "vane_3", "vane_4", "vane_5"],
        windows: vec![([420.0, -130.0], [700.0, -20.0]), ([-5.0, -10.0], [60.0, 110.0]), ([458.0, -110.0], [476.0, -96.0]), ([700.0, -200.0], [810.0, -60.0])],
    });
    v.push(Case {
        name: "hole",
        outline: Outline { loops: vec![ring(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], &[0, 2, 0, 1]), circle([1.5, 1.0], 0.3, 3)] },
        options: opts(0.12, 0.005, vec![w(0.004), None, None, w(0.004)]),
        names: vec!["walls", "inlet", "outlet", "cylinder"],
        windows: vec![([1.0, 0.5], [2.0, 1.5]), ([-0.05, -0.05], [0.5, 0.5])],
    });
    v.push(Case {
        name: "step",
        outline: Outline { loops: vec![ring(&[[0.0, 1.0], [0.0, 2.0], [10.0, 2.0], [10.0, 0.0], [2.0, 0.0], [2.0, 1.0]], &[1, 0, 2, 0, 0, 0])] }, 
        options: opts(0.15, 0.005, vec![w(0.005), None, None]),
        names: vec!["walls", "inlet", "outlet"],
        windows: vec![([1.5, -0.1], [3.0, 1.4]), ([1.9, 0.9], [2.1, 1.1])],
    });
    v.push(Case {
        name: "airfoil",
        outline: Outline { loops: vec![ring(&[[-5.0, -5.0], [10.0, -5.0], [10.0, 5.0], [-5.0, 5.0]], &[1]), naca(1.0, [0.0, 0.0], 5f64.to_radians(), 0)] },
        options: opts(0.5, 0.0005, vec![Some(LayerSpec { first: 0.0002, growth: 1.2, count: 20 }), None]),
        names: vec!["airfoil", "farfield"],
        windows: vec![([-0.2, -0.5], [1.3, 0.5]), ([0.9, -0.15], [1.1, -0.02]), ([-0.02, -0.03], [0.06, 0.03]), ([0.99, -0.092], [1.0, -0.083])],
    });
    v.push(Case {
        name: "fine",
        outline: channel(),
        options: opts(1.5, 0.05, vec![Some(LayerSpec { first: 0.02, growth: 1.15, count: 25 }), None, None, Some(LayerSpec { first: 0.02, growth: 1.15, count: 25 }), w(0.5), w(0.5), w(0.5), w(0.5)]),
        names: vec!["walls", "inlet", "outlet", "vane_1", "vane_2", "vane_3", "vane_4", "vane_5"],
        windows: vec![],
    });
    let mut plate = vec![ring(&[[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0]], &[0])];
    for i in 0..3 {
        for j in 0..3 {
            plate.push(circle([0.5 + i as f64, 0.5 + j as f64], 0.3 + 0.04 * (i + j) as f64, 1));
        }
    }
    v.push(Case {
        name: "plate",
        outline: Outline { loops: plate },
        options: opts(0.1, 0.002, vec![w(0.003), w(0.003)]),
        names: vec!["walls", "holes"],
        windows: vec![([1.5, 1.5], [3.0, 3.0]), ([2.86, 2.35], [3.01, 2.65])],
    });
    v
}

fn main() {
    let dir = std::env::args().nth(1).unwrap_or_else(|| "/tmp/w/m2".into());
    let only = std::env::args().nth(2);
    std::fs::create_dir_all(&dir).unwrap();
    for case in cases() {
        if only.as_deref().is_some_and(|o| o != case.name) {
            continue;
        }
        let t = std::time::Instant::now();
        match mesh(&case.outline, &case.options) {
            Ok(m) => {
                let q = quality::measure(&m);
                println!(
                    "{}: {:.2} s, {} nodes, {} tri, {} quad, check {:?}\n  quad sj least {:.3} at {:?} (flagged {}, poor {}), tri shape least {:.3} mean {:.3} at {:?} (flagged {}), min angle {:.1}, nonortho {:.1} at {:?}, skew {:.2}, growth {:.1}",
                    case.name, t.elapsed().as_secs_f64(), q.nodes, q.triangles, q.quads, quality::check(&m).map_err(|e| e.to_string()),
                    q.quad.least, q.quad.least_at, q.quad.flagged, q.quad.poor, q.triangle.least, q.triangle.mean, q.triangle.least_at, q.triangle.flagged, q.min_angle,
                    q.max_non_orthogonality, q.max_non_orthogonality_at, q.max_skewness, q.max_growth
                );
                // histogram of the smallest angle of the fill triangles
                let mut bins = [0usize; 6];
                for (c, k) in m.cells.iter().zip(&m.kinds) {
                    if *k == CellKind::Fill {
                        let p: Vec<[f64; 2]> = c.iter().map(|&v| m.nodes[v]).collect();
                        let mut least = 180f64;
                        for i in 0..3 {
                            let (u, v) = ([p[(i + 1) % 3][0] - p[i][0], p[(i + 1) % 3][1] - p[i][1]], [p[(i + 2) % 3][0] - p[i][0], p[(i + 2) % 3][1] - p[i][1]]);
                            least = least.min((u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1]).to_degrees());
                        }
                        bins[((least / 10.0) as usize).min(5)] += 1;
                        if least < 25.0 && std::env::var("WORST").is_ok() {
                            let free = c.iter().filter(|&&v| v >= m.free_from).count();
                            println!("    angle {least:.1} free {free} at {:.3?}", p[0]);
                        }
                    }
                }
                println!("  min-angle bins 0-10..50-60: {bins:?}; squeezed {}; corners {:?}", m.squeezed.len(), m.corners.iter().map(|c| (c.turn_degrees.round(), c.fan_sectors)).collect::<Vec<_>>());
                for s in m.squeezed.iter().take(3) {
                    println!("    squeezed at {:?} factor {:.3} first {:.5} length {:.3}", s.at, s.factor, s.first_height, s.length);
                }
                if std::env::var("WALL").is_ok() { println!("  wall 3: {:.2?}", wall_lengths(&m, 3)); }
                let names: Vec<String> = case.names.iter().map(|s| s.to_string()).collect();
                if case.name != "fine" {
                    std::fs::write(format!("{dir}/{}.svg", case.name), svg::svg(&m, &names, 1400.0, None)).unwrap();
                }
                for (i, w) in case.windows.iter().enumerate() {
                    std::fs::write(format!("{dir}/{}-{i}.svg", case.name), svg::svg(&m, &[], 1200.0, Some(*w))).unwrap();
                }
            }
            Err(e) => println!("{}: refused: {e}", case.name),
        }
    }
}

#[allow(dead_code)]
pub fn wall_lengths(m: &Mesh2, boundary: usize) -> Vec<f64> {
    m.boundary
        .iter()
        .filter(|e| e.boundary == boundary)
        .map(|e| {
            let (a, b) = (m.nodes[e.nodes[0]], m.nodes[e.nodes[1]]);
            ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
        })
        .collect()
}
