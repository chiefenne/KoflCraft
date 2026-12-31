//! What a person reads in the terminal: short text in place of the JSON,
//! which scripts and other programs keep getting (a pipe, a file, or
//! `--json`). The numbers stay in the files a command writes, and the text
//! names them.

use std::fmt::Write as _;
use std::path::Path;

use mesh_tools::{Diagnostic, Envelope};
use serde_json::Value;

/// Most lines of a result that has no text of its own.
const MOST_LINES: usize = 40;
/// Most entries of a list shown there.
const MOST_ENTRIES: usize = 12;

/// An error as sentences: what is wrong, where, and the way out.
pub fn error(d: &Diagnostic) -> String {
    let mut out = format!("Error: {}", sentence(&d.message));
    if let Some(path) = d.path.as_ref().filter(|p| !d.message.contains(*p)) {
        let _ = write!(out, "\n  Where: {path}");
    }
    if let Some(fix) = d.fix {
        let _ = write!(out, "\n  What to do: {fix}");
    }
    let _ = write!(out, "\n  Code: {}", d.code);
    out
}

/// The text of a finished command.
pub fn result(envelope: &Envelope) -> String {
    let r = &envelope.result;
    match envelope.tool.as_str() {
        "mesh.build" => mesh(r),
        "system.commands" => commands(r),
        "diag.codes" => codes(r),
        _ => plain(r),
    }
}

/// The tools with the first sentence of each.
pub fn commands(catalogue: &Value) -> String {
    let mut out = String::new();
    for t in catalogue["tools"].as_array().into_iter().flatten() {
        let summary = t["summary"].as_str().unwrap_or("");
        let first = summary.split(". ").next().unwrap_or(summary);
        let first = first.split(": ").next().unwrap_or(first);
        let short: String = first.chars().take(90).collect();
        let more = if short.len() < first.len() { "…" } else { "" };
        let _ = writeln!(out, "{:<26} {short}{more}", t["id"].as_str().unwrap_or(""));
    }
    out.push_str("\nEverything about them: docs/tools.md, or add --json.");
    out
}

/// The diagnostic codes with their meaning and fix.
fn codes(r: &Value) -> String {
    let mut out = String::new();
    for c in r["codes"].as_array().into_iter().flatten() {
        let of = |key: &str| c[key].as_str().unwrap_or("");
        let _ = write!(out, "{:<9} {}", of("code"), of("meaning"));
        if !of("fix").is_empty() {
            let _ = write!(out, "\n{:<9} What to do: {}", "", of("fix"));
        }
        out.push('\n');
    }
    out.trim_end().to_string()
}

/// A first capital and a full stop.
fn sentence(s: &str) -> String {
    let mut t = s.trim().to_string();
    // a list ends as it is
    if !t.ends_with(['.', '!', '?', ':']) && !t.contains('\n') {
        t.push('.');
    }
    // a name or a path at the start keeps its letters
    let first = t.split_whitespace().next().unwrap_or("");
    if first.chars().all(|c| c.is_ascii_lowercase()) && !first.is_empty() {
        t[..1].make_ascii_uppercase();
    }
    t
}

/// A count with a space between the thousands.
fn count(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(' ');
        }
        out.push(c);
    }
    out
}

/// A number with four significant digits.
pub(crate) fn number(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let power = x.abs().log10().floor() as i32;
    if (-4..=6).contains(&power) {
        let s = format!("{x:.*}", (3 - power).max(0) as usize);
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    } else {
        format!("{x:.3e}")
    }
}

fn line(out: &mut String, name: &str, value: impl std::fmt::Display) {
    let _ = writeln!(out, "  {name:<16}{value}");
}

/// The mesh, or the plan of one, that a build wrote.
fn mesh(r: &Value) -> String {
    let folder = r["output"].as_str().unwrap_or("").trim_end_matches('/');
    let read = |file: &str| std::fs::read_to_string(Path::new(folder).join(file)).ok();
    let evidence: Option<Value> =
        read("mesh-evidence.json").and_then(|t| serde_json::from_str(&t).ok());
    let mut out = String::new();
    let Some(evidence) = evidence else {
        let _ = writeln!(out, "The plan is in {folder}. No mesh was made.\n");
        ending(&mut out, r, folder, None);
        return out;
    };
    let summary = &evidence["summary"];
    let _ = writeln!(out, "The mesh is in {folder}.\n");
    line(
        &mut out,
        "Cells",
        count(summary["cells"].as_u64().unwrap_or(0)),
    );
    if let Some(made) = r["mesher"]["made"].as_str() {
        line(
            &mut out,
            "Made of",
            if made == "polyhedral everywhere" {
                "polyhedra"
            } else {
                made
            },
        );
    }
    if let Some(s) = r["units"]["size"].as_array() {
        let s: Vec<String> = s.iter().filter_map(Value::as_f64).map(number).collect();
        let unit = r["units"]["geometry"].as_str().unwrap_or("");
        let taken = if unit == "m" {
            String::new()
        } else {
            format!(" (the numbers of the file are taken as {unit})")
        };
        line(&mut out, "Part size", format!("{} m{taken}", s.join(" x ")));
    }
    let bad = |key: &str| summary[key].as_u64().unwrap_or(0);
    line(
        &mut out,
        "Checks",
        if bad("inverted_faces") + bad("tangled_cells") == 0 {
            "passed: closed cells, none inverted, none tangled".to_string()
        } else {
            format!(
                "{} inverted faces, {} tangled cells",
                bad("inverted_faces"),
                bad("tangled_cells")
            )
        },
    );
    let quality = read("foehncraft.report.toml").and_then(|t| t.parse::<toml::Table>().ok());
    if let Some(m) = quality.as_ref().and_then(|q| q.get("mesh")?.as_table()) {
        let worst = m
            .get("worst_non_orthogonality_deg")
            .and_then(toml::Value::as_float);
        let over = m.get("faces_over_70_deg").and_then(toml::Value::as_integer);
        if let (Some(worst), Some(over)) = (worst, over) {
            line(
                &mut out,
                "Worst angle",
                format!("{worst:.0}° non-orthogonality, {over} faces above 70°"),
            );
        }
    }
    let patches: Vec<&Value> = (summary["patches"].as_array().into_iter().flatten()).collect();
    if !patches.is_empty() {
        let _ = writeln!(out, "\n  Patches");
        let wide = patches
            .iter()
            .filter_map(|p| p["name"].as_str())
            .map(str::len)
            .max()
            .unwrap_or(0);
        for p in patches.iter().take(MOST_LINES) {
            let _ = writeln!(
                out,
                "    {:<wide$}  {:<10}{:>9} faces",
                p["name"].as_str().unwrap_or(""),
                p["role"].as_str().unwrap_or(""),
                count(p["faces"].as_u64().unwrap_or(0))
            );
        }
        if patches.len() > MOST_LINES {
            let _ = writeln!(out, "    and {} more", patches.len() - MOST_LINES);
        }
    }
    openings(&mut out, r);
    ending(&mut out, r, folder, Some("report.json"));
    out
}

/// The layers each opening got, and why one got none.
fn openings(out: &mut String, r: &Value) {
    let slabs = &r["report"]["opening_slabs"];
    let rows = slabs["slabs"].as_array().map_or(&[][..], Vec::as_slice);
    let left_out = slabs["skipped"].as_array().map_or(&[][..], Vec::as_slice);
    if rows.is_empty() && left_out.is_empty() {
        return;
    }
    let unit = r["units"]["geometry"].as_str().unwrap_or("");
    let _ = writeln!(
        out,
        "\n  Layers at the openings{}",
        if slabs["first_at"] == "polyhedra" {
            ", from the polyhedra outwards"
        } else {
            ""
        }
    );
    let name = |v: &Value| v["name"].as_str().unwrap_or("").to_string();
    let wide = (rows.iter().chain(left_out))
        .map(|v| name(v).len())
        .max()
        .unwrap_or(0);
    for s in rows {
        let of = |key: &str| s[key].as_f64();
        let first = of("first_height").unwrap_or(0.0);
        // before settings version 3 the first one lay at the opening
        let heights = match of("last_height") {
            Some(last) => format!("{} to {} {unit}", number(first), number(last)),
            None => format!("the first {} {unit}", number(first)),
        };
        // the default height is halved where there is no room for it
        let thin = of("opening_edge").filter(|&cell| {
            s["as_asked"] == false && slabs["first_at"] == "polyhedra" && first < 0.75 * cell
        });
        let whose = if let Some(cell) = thin {
            format!(
                ", thinner than the cells ({} {unit}): no room for more",
                number(cell)
            )
        } else if s["as_asked"] == true {
            ", as set".to_string()
        } else {
            String::new()
        };
        let _ = writeln!(
            out,
            "    {:<wide$}  {} layers, {heights}, together {} {unit}{whose}",
            name(s),
            s["layers"].as_u64().unwrap_or(0),
            number(s["thickness"]["mean"].as_f64().unwrap_or(0.0)),
        );
    }
    for s in left_out {
        let _ = writeln!(
            out,
            "    {:<wide$}  none: {}",
            name(s),
            s["reason"].as_str().unwrap_or("")
        );
    }
}

/// The notes of a build, what to do next and where the numbers are.
fn ending(out: &mut String, r: &Value, folder: &str, report: Option<&str>) {
    let notes = [
        &r["mesher"]["why"],
        &r["surface_note"],
        &r["healed"]["note"],
        &r["overwrite_note"],
    ];
    let more = r["notes"].as_array().into_iter().flatten();
    for note in notes.into_iter().chain(more).filter_map(Value::as_str) {
        let _ = writeln!(out, "\n  Note: {}", sentence(note));
    }
    if let Some(next) = r["next"].as_str() {
        let _ = writeln!(out, "\n{next}");
    }
    if let Some(report) = report {
        let _ = write!(out, "\nAll numbers: {folder}/{report}");
    }
}

fn scalar(v: &Value) -> Option<String> {
    Some(match v {
        Value::Null => return None,
        Value::Bool(b) => if *b { "yes" } else { "no" }.to_string(),
        Value::Number(n) if n.is_f64() => number(n.as_f64().unwrap_or(0.0)),
        Value::Number(n) => n.to_string(),
        Value::String(s) => s.clone(),
        Value::Array(a) if a.is_empty() => "none".to_string(),
        Value::Array(a) if a.len() <= 6 && a.iter().all(|x| !x.is_object() && !x.is_array()) => {
            a.iter().filter_map(scalar).collect::<Vec<_>>().join(", ")
        }
        _ => return None,
    })
}

/// Any other result, one line a value, cut where it gets long.
fn plain(r: &Value) -> String {
    let mut lines = Vec::new();
    let mut last = Vec::new();
    match r {
        Value::Object(o) => {
            for (key, v) in o {
                match key.as_str() {
                    // what the file formats need and a person does not
                    "schema_version" | "format" | "format_version" => {}
                    // the sentence to act on goes last, nearest the prompt
                    "next" => last.extend(scalar(v)),
                    _ => show(&mut lines, key, v, 0),
                }
            }
        }
        v => lines.extend(scalar(v)),
    }
    let cut = lines.len() > MOST_LINES;
    if cut {
        lines.truncate(MOST_LINES);
        lines.push("…".into());
    }
    if !last.is_empty() {
        lines.push(String::new());
        lines.append(&mut last);
    }
    if cut {
        lines.push(String::new());
        lines.push("This is the start of the result; add --json for all of it.".into());
    }
    lines.join("\n")
}

fn show(lines: &mut Vec<String>, key: &str, v: &Value, depth: usize) {
    let pad = "  ".repeat(depth);
    let name = key.replace('_', " ");
    if let Some(s) = scalar(v) {
        lines.push(format!("{pad}{name}: {s}"));
        return;
    }
    match v {
        Value::Object(o) if !o.is_empty() => {
            lines.push(format!("{pad}{name}:"));
            for (k, v) in o {
                show(lines, k, v, depth + 1);
            }
        }
        Value::Array(a) => {
            lines.push(format!("{pad}{name} ({}):", a.len()));
            for x in a.iter().take(MOST_ENTRIES) {
                lines.push(format!("{pad}  - {}", entry(x)));
            }
            if a.len() > MOST_ENTRIES {
                lines.push(format!("{pad}  … {} more", a.len() - MOST_ENTRIES));
            }
        }
        _ => {}
    }
}

/// One entry of a list in one line: its plain values.
fn entry(v: &Value) -> String {
    match v {
        Value::Object(o) => o
            .iter()
            .filter_map(|(k, v)| Some(format!("{} {}", k.replace('_', " "), scalar(v)?)))
            .collect::<Vec<_>>()
            .join(", "),
        Value::Array(a) => format!("{} values", a.len()),
        v => scalar(v).unwrap_or_default(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep rule: numbers a person reads are rounded, never cut to zero.
    #[test]
    fn numbers_are_short_and_keep_their_size() {
        for (x, s) in [
            (4.4610438, "4.461"),
            (13.0, "13"),
            (0.025000000000000005, "0.025"),
            (1234567.0, "1234567"),
            (3.7e-11, "3.700e-11"),
        ] {
            assert_eq!(number(x), s);
        }
        assert_eq!(count(27198), "27 198");
    }
}
