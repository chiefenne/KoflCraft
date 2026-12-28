//! A picture of a 2D mesh as SVG (PL-40): layer cells and triangles in two
//! tints, the boundaries in a colour each.

use std::fmt::Write as _;

use super::{CellKind, Mesh2, P2};

const COLOURS: [&str; 8] = [
    "#1f2933", "#d9480f", "#1971c2", "#2f9e44", "#9c36b5", "#e8590c", "#0c8599", "#c2255c",
];

/// The tint of the cells that are set apart, and what the picture says
/// of them.
const APART: &str = "#ffd8a8";

/// The mesh, at most `width` pixels wide. `names` label the boundaries;
/// `window` cuts out a part (min, max).
pub fn svg(mesh: &Mesh2, names: &[String], width: f64, window: Option<(P2, P2)>) -> String {
    svg_with(mesh, names, width, window, &[], "")
}

/// [`svg`] with the cells numbered in `apart` in a tint of their own and
/// `label` beside the names as what they are: the free quads in a mesh of
/// blocks (PL-17).
pub fn svg_with(
    mesh: &Mesh2,
    names: &[String],
    width: f64,
    window: Option<(P2, P2)>,
    apart: &[usize],
    label: &str,
) -> String {
    let mut set_apart = vec![false; mesh.cells.len()];
    for &cell in apart {
        if let Some(mark) = set_apart.get_mut(cell) {
            *mark = true;
        }
    }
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
    let entries = names.len() + usize::from(!apart.is_empty());
    let height = span[1] * s + 20.0 + 18.0 * entries.div_ceil(3) as f64 + 6.0;
    let at = |p: P2| (10.0 + (p[0] - min[0]) * s, 10.0 + (max[1] - p[1]) * s);
    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}">"#
    );
    let _ = writeln!(out, r#"<rect width="100%" height="100%" fill="white"/>"#);
    let seen = |p: P2| p[0] >= min[0] && p[0] <= max[0] && p[1] >= min[1] && p[1] <= max[1];
    for (kind, fill, tinted) in [
        (CellKind::Fill, "#f1f3f5", false),
        (CellKind::Layer, "#d0ebff", false),
        (CellKind::Fill, APART, true),
    ] {
        if tinted && apart.is_empty() {
            continue;
        }
        let _ = write!(
            out,
            r##"<path fill="{fill}" stroke="#495057" stroke-width="0.35" stroke-linejoin="round" d=""##
        );
        for ((cell, k), &mark) in mesh.cells.iter().zip(&mesh.kinds).zip(&set_apart) {
            if (*k != kind && !mark) || mark != tinted || !cell.iter().any(|&v| seen(mesh.nodes[v]))
            {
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
    let boundaries = mesh
        .boundary
        .iter()
        .map(|e| e.boundary + 1)
        .max()
        .unwrap_or(0);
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
    for (b, name) in names.iter().enumerate() {
        let (column, row) = (b % 3, b / 3);
        let x = 10.0 + column as f64 * (width - 20.0) / 3.0;
        let y = span[1] * s + 28.0 + 18.0 * row as f64;
        let colour = COLOURS[b % COLOURS.len()];
        let _ = writeln!(
            out,
            r##"<rect x="{x:.0}" y="{:.0}" width="22" height="4" fill="{colour}"/><text x="{:.0}" y="{y:.0}" font-family="sans-serif" font-size="12" fill="#1f2933">{}</text>"##,
            y - 6.0,
            x + 28.0,
            name.replace('&', "&amp;").replace('<', "&lt;")
        );
    }
    if !apart.is_empty() {
        let (column, row) = (names.len() % 3, names.len() / 3);
        let x = 10.0 + column as f64 * (width - 20.0) / 3.0;
        let y = span[1] * s + 28.0 + 18.0 * row as f64;
        let _ = writeln!(
            out,
            r##"<rect x="{x:.0}" y="{:.0}" width="22" height="10" fill="{APART}" stroke="#495057" stroke-width="0.35"/><text x="{:.0}" y="{y:.0}" font-family="sans-serif" font-size="12" fill="#1f2933">{}</text>"##,
            y - 9.0,
            x + 28.0,
            escaped(label)
        );
    }
    out.push_str("</svg>\n");
    out
}

fn escaped(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;")
}

/// The outline of a section with the names of its boundaries (PL-07): the
/// part tinted, every boundary in its colour with its name beside it, and
/// the list of names with what `notes` says of each (its role).
pub fn outline(
    loops: &[Vec<(super::Curve, usize)>],
    names: &[String],
    notes: &[String],
    width: f64,
) -> String {
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    let mut lines: Vec<Vec<Vec<P2>>> = Vec::new();
    for l in loops {
        let mut of_loop = Vec::new();
        for (curve, _) in l {
            let line: Vec<P2> = curve
                .sample(1e-4 * curve.length(), 0.0)
                .into_iter()
                .map(|t| curve.point(t))
                .collect();
            for p in &line {
                for k in 0..2 {
                    min[k] = min[k].min(p[k]);
                    max[k] = max[k].max(p[k]);
                }
            }
            of_loop.push(line);
        }
        lines.push(of_loop);
    }
    let span = [(max[0] - min[0]).max(1e-300), (max[1] - min[1]).max(1e-300)];
    let margin = 70.0;
    let s = (width - 2.0 * margin) / span[0];
    let rows = names.len().div_ceil(3);
    let height = span[1] * s + 2.0 * margin + 18.0 * rows as f64 + 10.0;
    let at = |p: P2| (margin + (p[0] - min[0]) * s, margin + (max[1] - p[1]) * s);
    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}">"#
    );
    let _ = writeln!(out, r#"<rect width="100%" height="100%" fill="white"/>"#);
    // the part
    let _ = write!(
        out,
        r##"<path fill="#e7f5ff" fill-rule="evenodd" stroke="none" d=""##
    );
    for l in &lines {
        let mut first = true;
        for line in l {
            for &p in line {
                let (x, y) = at(p);
                let _ = write!(out, "{}{x:.2},{y:.2}", if first { "M" } else { "L" });
                first = false;
            }
        }
        out.push('Z');
    }
    let _ = writeln!(out, r#""/>"#);
    // the boundaries, and where the name of each goes: beside the middle
    // of its longest edge, on the side away from the part
    let mut label: Vec<Option<(f64, P2, P2)>> = vec![None; names.len()];
    for (l, of_loop) in loops.iter().zip(&lines) {
        for ((curve, b), line) in l.iter().zip(of_loop) {
            let colour = COLOURS[b % COLOURS.len()];
            let _ = write!(
                out,
                r#"<path fill="none" stroke="{colour}" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round" d=""#
            );
            for (i, &p) in line.iter().enumerate() {
                let (x, y) = at(p);
                let _ = write!(out, "{}{x:.2},{y:.2}", if i == 0 { "M" } else { "L" });
            }
            let _ = writeln!(out, r#""/>"#);
            let length = curve.length();
            if let Some(slot) = label.get_mut(*b)
                && slot.is_none_or(|(most, ..)| length > most)
            {
                let t = curve.tangent(0.5);
                // the part lies left of its outline: the name goes right
                *slot = Some((length, curve.point(0.5), [t[1], -t[0]]));
            }
        }
    }
    // a boundary that is inner loops only (a body) has its name above it
    let mut above: Vec<Option<(P2, P2)>> = vec![None; names.len()];
    let mut outer_too = vec![false; names.len()];
    for (li, (l, of_loop)) in loops.iter().zip(&lines).enumerate() {
        for ((_, b), line) in l.iter().zip(of_loop) {
            if *b >= names.len() {
                continue;
            }
            if li == 0 {
                outer_too[*b] = true;
            }
            for p in line {
                let (lo, hi) = above[*b].get_or_insert((*p, *p));
                *lo = [lo[0].min(p[0]), lo[1].min(p[1])];
                *hi = [hi[0].max(p[0]), hi[1].max(p[1])];
            }
        }
    }
    for (b, name) in names.iter().enumerate() {
        let Some((_, p, away)) = label[b] else {
            continue;
        };
        let (mut x, mut y) = at(p);
        // the picture's y runs down
        let (mut dx, mut dy) = (away[0] * 14.0, -away[1] * 14.0);
        if let (false, Some((lo, hi))) = (outer_too[b], above[b]) {
            (x, y) = at([0.5 * (lo[0] + hi[0]), hi[1]]);
            (dx, dy) = (0.0, -12.0);
        }
        let anchor = if dx > 4.0 {
            "start"
        } else if dx < -4.0 {
            "end"
        } else {
            "middle"
        };
        let colour = COLOURS[b % COLOURS.len()];
        let _ = writeln!(
            out,
            r##"<text x="{:.1}" y="{:.1}" text-anchor="{anchor}" font-family="sans-serif" font-size="13" font-weight="600" fill="{colour}" stroke="white" stroke-width="3" paint-order="stroke">{}</text>"##,
            x + dx,
            y + dy + 4.0,
            escaped(name)
        );
    }
    for (b, name) in names.iter().enumerate() {
        let (column, row) = (b % 3, b / 3);
        let x = margin + column as f64 * (width - 2.0 * margin) / 3.0;
        let y = span[1] * s + 2.0 * margin + 8.0 + 18.0 * row as f64;
        let colour = COLOURS[b % COLOURS.len()];
        let note = notes.get(b).map(|n| format!(" ({n})")).unwrap_or_default();
        let _ = writeln!(
            out,
            r##"<rect x="{x:.0}" y="{:.0}" width="22" height="4" fill="{colour}"/><text x="{:.0}" y="{y:.0}" font-family="sans-serif" font-size="12" fill="#1f2933">{}{}</text>"##,
            y - 6.0,
            x + 28.0,
            escaped(name),
            escaped(&note)
        );
    }
    out.push_str("</svg>\n");
    out
}
