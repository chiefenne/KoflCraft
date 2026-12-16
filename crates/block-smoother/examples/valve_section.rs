//! The relief valve section of the container case: builds the grid,
//! smooths it at a list of lifts with warm starts, prints what the
//! smoother did and writes each grid as an SVG picture.
//!
//!     cargo run --release -p block-smoother --example valve_section -- OUT_DIR [LIFT ...]

use block_smoother::plane::{Options, min_corner_sine, smooth};
use block_smoother::topology::{Grid, P2};
use block_smoother::valve::{ValveSection, lifted};
use std::fmt::Write as _;
use std::time::Instant;

fn svg(g: &Grid, x: &[P2], window: [f64; 4], title: &str) -> String {
    let [x0, y0, x1, y1] = window;
    let w = 1000.0;
    let h = w * (y1 - y0) / (x1 - x0);
    let sx = |p: P2| (p[0] - x0) / (x1 - x0) * w;
    let sy = |p: P2| h - (p[1] - y0) / (y1 - y0) * h;
    let mut s = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{:.0}\" viewBox=\"0 0 {w} {h}\"><rect width=\"100%\" height=\"100%\" fill=\"white\"/><g fill=\"none\" stroke=\"#1f4e79\" stroke-width=\"0.6\">",
        h + 30.0
    );
    for q in &g.quads {
        let inside = q.iter().any(|&n| {
            let p = x[n];
            p[0] >= x0 && p[0] <= x1 && p[1] >= y0 && p[1] <= y1
        });
        if !inside {
            continue;
        }
        let pts: Vec<String> = q
            .iter()
            .map(|&n| format!("{:.2},{:.2}", sx(x[n]), sy(x[n])))
            .collect();
        let _ = write!(s, "<polygon points=\"{}\"/>", pts.join(" "));
    }
    let _ = write!(
        s,
        "</g><text x=\"8\" y=\"{:.0}\" font-family=\"sans-serif\" font-size=\"16\">{title}</text></svg>",
        h + 22.0
    );
    s
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = args
        .first()
        .cloned()
        .unwrap_or_else(|| "valve_section".into());
    let lifts: Vec<f64> = if args.len() > 1 {
        args[1..]
            .iter()
            .map(|a| a.parse().map_err(|e| format!("{a}: {e}")))
            .collect::<Result<_, _>>()?
    } else {
        vec![0.0, 0.0005, 0.001, 0.005, 0.02, 0.05, 0.1, 0.15]
    };
    std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let s = ValveSection::default();
    let v = s.topology()?;
    let g = Grid::build(&v.topology)?;
    println!(
        "{} cells, {} nodes, {} blocks",
        g.quads.len(),
        g.nodes,
        v.topology.blocks.len()
    );
    let opts = Options::default();
    let mut x = g.reference();
    let mut t_prev = x.clone();
    for lift in lifts {
        let target = g.tfi(&lifted(&v, lift));
        let start: Vec<P2> = x
            .iter()
            .zip(target.iter().zip(&t_prev))
            .map(|(a, (t, p))| [a[0] + t[0] - p[0], a[1] + t[1] - p[1]])
            .collect();
        let t0 = Instant::now();
        let (y, r) = smooth(&g, &target, &start, &opts)?;
        println!(
            "lift {lift:.4} m: {} iterations, {} outer, converged {}, min det {:.3} -> {:.3}, min sine TFI {:.3} start {:.3} smoothed {:.3}, {:.2} s",
            r.iterations,
            r.outer_steps,
            r.converged,
            r.min_det_before,
            r.min_det_after,
            min_corner_sine(&g, &target),
            min_corner_sine(&g, &start),
            min_corner_sine(&g, &y),
            t0.elapsed().as_secs_f64()
        );
        let xc = 0.5 * s.width;
        let yr = s.height + s.roof;
        for (name, win) in [
            ("whole", [0.0, 0.0, s.width, s.top]),
            ("valve", [xc - 1.0, yr - 0.25, xc + 1.0, yr + 0.35]),
            (
                "corner",
                [
                    xc - 0.5 * s.plate_width - 0.03,
                    yr - 0.02,
                    xc - 0.5 * s.vent + 0.03,
                    yr + 0.02 + lift,
                ],
            ),
        ] {
            let f = format!("{out}/{name}_lift_{:05.1}mm.svg", lift * 1e3);
            std::fs::write(
                &f,
                svg(&g, &y, win, &format!("{name}, lift {:.1} mm", lift * 1e3)),
            )
            .map_err(|e| e.to_string())?;
        }
        x = y;
        t_prev = target;
    }
    Ok(())
}
