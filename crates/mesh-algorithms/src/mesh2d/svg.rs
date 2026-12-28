//! A picture of a 2D mesh as SVG (PL-40): layer cells and triangles in two
//! tints, the boundaries in a colour each.

use std::fmt::Write as _;

use super::{CellKind, Mesh2, P2};

const COLOURS: [&str; 8] = [
    "#1f2933", "#d9480f", "#1971c2", "#2f9e44", "#9c36b5", "#e8590c", "#0c8599", "#c2255c",
];

/// The mesh, at most `width` pixels wide. `names` label the boundaries;
/// `window` cuts out a part (min, max).
pub fn svg(mesh: &Mesh2, names: &[String], width: f64, window: Option<(P2, P2)>) -> String {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for p in &mesh.nodes {
        for k in 0..2 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    if let Some((a, b)) = window {
        min = a;
        max = b;
    }
    let span = [(max[0] - min[0]).max(1e-300), (max[1] - min[1]).max(1e-300)];
    let s = (width - 20.0) / span[0];
    let height = span[1] * s + 20.0 + 18.0 * names.len().min(12) as f64;
    let at = |p: P2| (10.0 + (p[0] - min[0]) * s, 10.0 + (max[1] - p[1]) * s);
    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}">"#
    );
    let _ = writeln!(out, r#"<rect width="100%" height="100%" fill="white"/>"#);
    let seen = |p: P2| {
        p[0] >= min[0] && p[0] <= max[0] && p[1] >= min[1] && p[1] <= max[1]
    };
    for (kind, fill) in [(CellKind::Fill, "#f1f3f5"), (CellKind::Layer, "#d0ebff")] {
        let _ = write!(
            out,
            r##"<path fill="{fill}" stroke="#495057" stroke-width="0.35" stroke-linejoin="round" d=""##
        );
        for (cell, k) in mesh.cells.iter().zip(&mesh.kinds) {
            if *k != kind || !cell.iter().any(|&v| seen(mesh.nodes[v])) {
                continue;
            }
            for (i, &v) in cell.iter().enumerate() {
                let (x, y) = at(mesh.nodes[v]);
                let _ = write!(out, "{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" });
            }
            out.push('Z');
        }
        let _ = writeln!(out, r#""/>"#);
    }
    let boundaries = mesh.boundary.iter().map(|e| e.boundary + 1).max().unwrap_or(0);
    for b in 0..boundaries {
        let colour = COLOURS[b % COLOURS.len()];
        let _ = write!(
            out,
            r#"<path fill="none" stroke="{colour}" stroke-width="1.6" stroke-linecap="round" d=""#
        );
        for e in mesh.boundary.iter().filter(|e| e.boundary == b) {
            let (p, q) = (mesh.nodes[e.nodes[0]], mesh.nodes[e.nodes[1]]);
            if !seen(p) && !seen(q) {
                continue;
            }
            let ((x0, y0), (x1, y1)) = (at(p), at(q));
            let _ = write!(out, "M{x0:.2},{y0:.2}L{x1:.2},{y1:.2}");
        }
        let _ = writeln!(out, r#""/>"#);
    }
    for (b, name) in names.iter().enumerate().take(12) {
        let y = span[1] * s + 28.0 + 18.0 * b as f64;
        let colour = COLOURS[b % COLOURS.len()];
        let _ = writeln!(
            out,
            r##"<rect x="10" y="{:.0}" width="22" height="4" fill="{colour}"/><text x="38" y="{:.0}" font-family="sans-serif" font-size="12" fill="#1f2933">{}</text>"##,
            y - 6.0,
            y,
            name.replace('&', "&amp;").replace('<', "&lt;")
        );
    }
    out.push_str("</svg>\n");
    out
}
