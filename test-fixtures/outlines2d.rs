//! Outlines for the tests and the benchmark of the 2D mesher: made-up
//! parts with round numbers (requirements section 4h).

use mesh_algorithms::mesh2d::size::SizeOptions;
use mesh_algorithms::mesh2d::{Curve, Edge, LayerSpec, Loop, Options, Outline, Placement};

/// A closed polygon; `boundary` gives the boundary of each side in turn
/// (repeated when shorter).
pub fn ring(points: &[[f64; 2]], boundary: &[usize]) -> Loop {
    let n = points.len();
    Loop {
        edges: (0..n)
            .map(|i| Edge {
                curve: Curve::line(points[i], points[(i + 1) % n]),
                boundary: boundary[i % boundary.len()],
            })
            .collect(),
    }
}

/// A circle of two half arcs, counter-clockwise.
pub fn circle(c: [f64; 2], r: f64, boundary: usize) -> Loop {
    let a = [c[0] + r, c[1]];
    let b = [c[0] - r, c[1]];
    Loop {
        edges: vec![
            Edge {
                curve: Curve::arc(c, a, b, true),
                boundary,
            },
            Edge {
                curve: Curve::arc(c, b, a, true),
                boundary,
            },
        ],
    }
}

/// A NACA 0012 with a sharp tail: the nose at `at`, the chord turned
/// clockwise by `angle` (the angle of attack of a flow along x).
pub fn naca(chord: f64, at: [f64; 2], angle: f64, boundary: usize) -> Loop {
    // the last coefficient closes the tail
    let y = |x: f64| {
        0.6 * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3)
            - 0.1036 * x.powi(4))
    };
    let n = 400;
    let place = |x: f64, y: f64| {
        let (s, c) = angle.sin_cos();
        [
            at[0] + chord * (x * c + y * s),
            at[1] + chord * (-x * s + y * c),
        ]
    };
    // the upper side from the tail to the nose, the lower side back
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
    // a side has many points: the straight line is never taken
    let smooth = |points: Vec<[f64; 2]>| {
        let (a, b) = (points[0], points[points.len() - 1]);
        Curve::smooth(points).unwrap_or(Curve::line(a, b))
    };
    Loop {
        edges: vec![
            Edge {
                curve: smooth(upper),
                boundary,
            },
            Edge {
                curve: smooth(lower),
                boundary,
            },
        ],
    }
}

/// A duct bend with five teardrop guide vanes, the shape of the flue gas
/// channel fixture in millimetres: walls 0, inlet 1, outlet 2, the vanes 3
/// to 7.
pub fn channel() -> Outline {
    let l = |a, b| Curve::line(a, b);
    let mut outer = vec![
        (l([800.0, -900.0], [800.0, -121.8847]), 0),
        (
            Curve::arc(
                [750.0, -121.8847],
                [800.0, -121.8847],
                [783.3333, -84.6169],
                true,
            ),
            0,
        ),
        (
            Curve::arc([300.0, -625.0], [783.3333, -84.6169], [300.0, 100.0], true),
            0,
        ),
        (l([300.0, 100.0], [0.0, 100.0]), 0),
        (l([0.0, 100.0], [0.0, 0.0]), 1),
        (l([0.0, 0.0], [300.0, 0.0]), 0),
        (
            Curve::arc([300.0, -100.0], [300.0, 0.0], [400.0, -100.0], false),
            0,
        ),
        (l([400.0, -100.0], [400.0, -900.0]), 0),
        (l([400.0, -900.0], [800.0, -900.0]), 2),
    ];
    // the lines end where the next curve starts
    let n = outer.len();
    for i in 0..n {
        let s = outer[(i + 1) % n].0.start();
        if let Curve::Line { b, .. } = &mut outer[i].0 {
            *b = s;
        }
    }
    let mut loops = vec![Loop {
        edges: outer
            .into_iter()
            .map(|(curve, boundary)| Edge { curve, boundary })
            .collect(),
    }];
    for i in 0..5 {
        let x = 50.0 * i as f64;
        let (cn, ct) = ([460.0 + x, -55.0], [476.1639 + x, -96.9968]);
        // the two common tangents of the nose and the tail circle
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
            edges: edges
                .into_iter()
                .map(|curve| Edge {
                    curve,
                    boundary: 3 + i,
                })
                .collect(),
        });
    }
    Outline { loops }
}

/// A duct of 4 x 2 with a cylinder: walls 0, inlet 1, outlet 2, cylinder 3.
pub fn cylinder_in_duct() -> Outline {
    Outline {
        loops: vec![
            ring(
                &[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]],
                &[0, 2, 0, 1],
            ),
            circle([1.5, 1.0], 0.3, 3),
        ],
    }
}

/// A backward-facing step: walls 0, inlet 1, outlet 2.
pub fn backward_step() -> Outline {
    Outline {
        loops: vec![ring(
            &[
                [0.0, 1.0],
                [0.0, 2.0],
                [10.0, 2.0],
                [10.0, 0.0],
                [2.0, 0.0],
                [2.0, 1.0],
            ],
            &[1, 0, 2, 0, 0, 0],
        )],
    }
}

/// An airfoil at 5° in a box: airfoil 0, far field 1.
pub fn airfoil_in_box() -> Outline {
    Outline {
        loops: vec![
            ring(
                &[[-5.0, -5.0], [10.0, -5.0], [10.0, 5.0], [-5.0, 5.0]],
                &[1],
            ),
            naca(1.0, [0.0, 0.0], 5f64.to_radians(), 0),
        ],
    }
}

/// A plate of 3 x 3 with nine holes that come close to each other and to
/// the wall: walls 0, holes 1.
pub fn plate_with_holes() -> Outline {
    let mut loops = vec![ring(
        &[[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0]],
        &[0],
    )];
    for i in 0..3 {
        for j in 0..3 {
            loops.push(circle(
                [0.5 + i as f64, 0.5 + j as f64],
                0.3 + 0.04 * (i + j) as f64,
                1,
            ));
        }
    }
    Outline { loops }
}

/// A main wing with a slat and a flap, each a NACA 0012 of its own size,
/// in a box: the three elements 0, 1, 2, the far field 3.
pub fn three_element_wing() -> Outline {
    Outline {
        loops: vec![
            ring(&[[-4.0, -4.0], [8.0, -4.0], [8.0, 4.0], [-4.0, 4.0]], &[3]),
            naca(0.18, [-0.2, -0.04], -20f64.to_radians(), 0),
            naca(1.0, [0.0, 0.0], 4f64.to_radians(), 1),
            naca(0.3, [1.03, -0.1], 25f64.to_radians(), 2),
        ],
    }
}

/// The options of a case: the sizes and the layers of each boundary.
pub fn options(max: f64, min: f64, layers: Vec<Option<LayerSpec>>) -> Options {
    Options {
        size: SizeOptions {
            max,
            min,
            per_circle: 32.0,
            across_gap: 8.0,
            growth: 1.2,
            zones: Vec::new(),
        },
        layers,
        fan_above: 60f64.to_radians(),
        smoothing: 3,
        placement: Placement::Frontal,
    }
}

pub fn wall(first: f64, count: usize) -> Option<LayerSpec> {
    Some(LayerSpec {
        first,
        growth: 1.2,
        count,
    })
}

/// The test outlines with the settings they are meshed with: the cases of
/// the tests and of the benchmark (research/mesher-2d.md).
pub fn cases() -> Vec<(&'static str, Outline, Options)> {
    let w = |first| wall(first, 8);
    vec![
        (
            "channel",
            channel(),
            options(
                16.0,
                0.3,
                vec![w(0.5), None, None, w(0.5), w(0.5), w(0.5), w(0.5), w(0.5)],
            ),
        ),
        (
            "cylinder in a duct",
            cylinder_in_duct(),
            options(0.12, 0.005, vec![w(0.004), None, None, w(0.004)]),
        ),
        (
            "backward step",
            backward_step(),
            options(0.15, 0.005, vec![w(0.005), None, None]),
        ),
        (
            "airfoil",
            airfoil_in_box(),
            options(0.5, 0.0005, vec![wall(0.0002, 20), None]),
        ),
        (
            "plate with holes",
            plate_with_holes(),
            options(0.1, 0.002, vec![w(0.003), w(0.003)]),
        ),
        (
            "three-element wing",
            three_element_wing(),
            options(
                0.4,
                0.0004,
                vec![wall(0.0002, 16), wall(0.0002, 16), wall(0.0002, 16), None],
            ),
        ),
    ]
}
