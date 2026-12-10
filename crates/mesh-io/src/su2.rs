//! Reader of SU2 native mesh files (`.su2`, ASCII) into the hand-off mesh,
//! so that `motion.transfer` can measure the overlap of two meshes that
//! FoehnCraft runs on (stage AS9b of FoehnCraft: a fine run starts from the
//! result of a coarser one).
//!
//! Written from the public description of the format in the SU2 user
//! documentation ("Mesh File"): `NDIME=`, `NELEM=` (one cell per line: its
//! VTK type and node indices from 0, optionally the element index),
//! `NPOIN=` (x y [z], optionally the node index), `NMARK=` with
//! `MARKER_TAG=` and `MARKER_ELEMS=` blocks; `%` starts a comment.
//!
//! - Cells keep the order of the file: cell `c` is the `c`-th element of
//!   `NELEM=`, which is the input order FoehnCraft gives its cells
//!   (`OriginalCellIds`).
//! - 3D: tetrahedra (VTK 10), hexahedra (12), prisms (13), pyramids (14);
//!   markers of triangles (5) and quadrilaterals (9).
//! - 2D: triangles (5) and quadrilaterals (9) are extruded one layer in z,
//!   from z = 0 to z = `thickness`, as FoehnCraft extrudes them: node `i`
//!   at z = 0 and node `i + n` at the top; triangles become prisms,
//!   quadrilaterals hexahedra; markers of lines (3) name the side faces,
//!   and the two planes are the patches `zmin` and `zmax`.
//! - One zone only; higher-order elements are refused. Every broken input
//!   ends in an error, never a panic: counts are checked against what the
//!   file holds and every node index against the nodes.

use mesh_core::geometry::Vec3;

use crate::handoff::{CellFaces, HandoffError, HandoffMesh, Patch, PatchRole};

const LINE: u32 = 3;
const TRIANGLE: u32 = 5;
const QUADRILATERAL: u32 = 9;
const TETRAHEDRON: u32 = 10;
const HEXAHEDRON: u32 = 12;
const PRISM: u32 = 13;
const PYRAMID: u32 = 14;

fn fail<T>(message: impl Into<String>) -> Result<T, HandoffError> {
    Err(HandoffError(message.into()))
}

/// Whether `data` looks like an SU2 mesh: text whose first keyword is one
/// of the SU2 sections.
pub fn sniff(data: &[u8]) -> bool {
    let head = &data[..data.len().min(4096)];
    let Ok(text) =
        std::str::from_utf8(head).or_else(|e| std::str::from_utf8(&head[..e.valid_up_to()]))
    else {
        return false;
    };
    text.lines()
        .map(str::trim)
        .find(|l| !l.is_empty() && !l.starts_with('%'))
        .is_some_and(|l| {
            ["NDIME", "NELEM", "NPOIN", "NMARK", "NZONE"]
                .iter()
                .any(|k| l.starts_with(k))
        })
}

/// The meaningful lines: comments and blank lines dropped.
struct Lines<'a> {
    inner: std::iter::Peekable<std::str::Lines<'a>>,
    number: usize,
}

impl<'a> Lines<'a> {
    fn next(&mut self) -> Option<&'a str> {
        for l in self.inner.by_ref() {
            self.number += 1;
            let l = l.split('%').next().unwrap_or("").trim();
            if !l.is_empty() {
                return Some(l);
            }
        }
        None
    }
}

/// `KEY= value` of a line, if the line is that key.
fn keyword<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let rest = line.strip_prefix(key)?;
    let rest = rest.trim_start();
    Some(rest.strip_prefix('=').unwrap_or(rest).trim())
}

fn count(value: &str, key: &str, line: usize, left: usize) -> Result<usize, HandoffError> {
    let n = value
        .split_whitespace()
        .next()
        .and_then(|v| v.parse::<usize>().ok());
    match n {
        // every entry takes at least one more line than the file has left
        Some(n) if n <= left => Ok(n),
        Some(n) => fail(format!(
            "line {line}: {key}= {n} is more than the {left} lines left in the file"
        )),
        None => fail(format!("line {line}: {key}= needs a count, not '{value}'")),
    }
}

struct Element {
    kind: u32,
    nodes: Vec<usize>,
}

fn element(line: &str, number: usize) -> Result<Element, HandoffError> {
    let mut it = line.split_whitespace();
    let kind: u32 = match it.next().and_then(|v| v.parse().ok()) {
        Some(k) => k,
        None => return fail(format!("line {number}: an element needs its VTK type")),
    };
    let n = match kind {
        LINE => 2,
        TRIANGLE => 3,
        QUADRILATERAL | TETRAHEDRON => 4,
        PYRAMID => 5,
        PRISM => 6,
        HEXAHEDRON => 8,
        t => {
            return fail(format!(
                "line {number}: element type {t} is not a linear SU2 element (3, 5, 9, 10, 12, 13, 14)"
            ));
        }
    };
    let mut nodes = Vec::with_capacity(n);
    for _ in 0..n {
        match it.next().and_then(|v| v.parse::<usize>().ok()) {
            Some(v) => nodes.push(v),
            None => {
                return fail(format!(
                    "line {number}: element type {kind} needs {n} node indices"
                ));
            }
        }
    }
    Ok(Element { kind, nodes })
}

/// The outward face rings of a linear cell from its VTK node order (the
/// orientation is fixed afterwards by [`CellFaces::outward`]).
fn cell_rings(kind: u32, v: &[usize]) -> Vec<Vec<usize>> {
    let r = |ids: &[usize]| ids.iter().map(|&i| v[i]).collect::<Vec<_>>();
    match kind {
        TETRAHEDRON => vec![r(&[0, 2, 1]), r(&[0, 1, 3]), r(&[1, 2, 3]), r(&[2, 0, 3])],
        PYRAMID => vec![
            r(&[0, 3, 2, 1]),
            r(&[0, 1, 4]),
            r(&[1, 2, 4]),
            r(&[2, 3, 4]),
            r(&[3, 0, 4]),
        ],
        PRISM => vec![
            r(&[0, 2, 1]),
            r(&[3, 4, 5]),
            r(&[0, 1, 4, 3]),
            r(&[1, 2, 5, 4]),
            r(&[2, 0, 3, 5]),
        ],
        // HEXAHEDRON
        _ => vec![
            r(&[0, 3, 2, 1]),
            r(&[4, 5, 6, 7]),
            r(&[0, 1, 5, 4]),
            r(&[1, 2, 6, 5]),
            r(&[2, 3, 7, 6]),
            r(&[3, 0, 4, 7]),
        ],
    }
}

/// Reads an SU2 mesh; `thickness` is the layer thickness of a 2D mesh
/// (FoehnCraft's `mesh.thickness`) and must be given for one.
pub fn read(data: &[u8], thickness: Option<f64>) -> Result<HandoffMesh, HandoffError> {
    let text = match std::str::from_utf8(data) {
        Ok(t) => t,
        Err(e) => {
            return fail(format!(
                "the SU2 file is not text (byte {})",
                e.valid_up_to()
            ));
        }
    };
    let total = text.lines().count();
    let mut lines = Lines {
        inner: text.lines().peekable(),
        number: 0,
    };
    let mut ndime = None;
    let mut elements: Vec<Element> = Vec::new();
    let mut points: Vec<Vec3> = Vec::new();
    let mut markers: Vec<(String, Vec<Element>)> = Vec::new();
    let mut seen_points = false;
    while let Some(line) = lines.next() {
        let at = lines.number;
        let left = total.saturating_sub(at);
        if let Some(v) = keyword(line, "NDIME") {
            ndime = match v.parse::<usize>() {
                Ok(d @ (2 | 3)) => Some(d),
                _ => return fail(format!("line {at}: NDIME= must be 2 or 3, not '{v}'")),
            };
        } else if let Some(v) = keyword(line, "NZONE") {
            if v.parse::<usize>().ok() != Some(1) {
                return fail(format!(
                    "line {at}: NZONE= {v}: only meshes of one zone are read"
                ));
            }
        } else if keyword(line, "IZONE").is_some() {
            // the one zone
        } else if let Some(v) = keyword(line, "NELEM") {
            let n = count(v, "NELEM", at, left)?;
            elements.reserve(n);
            for _ in 0..n {
                let Some(l) = lines.next() else {
                    return fail("the file ends inside NELEM=");
                };
                elements.push(element(l, lines.number)?);
            }
        } else if let Some(v) = keyword(line, "NPOIN") {
            let n = count(v, "NPOIN", at, left)?;
            let d = match ndime {
                Some(d) => d,
                None => return fail(format!("line {at}: NPOIN= before NDIME=")),
            };
            points.reserve(n);
            for _ in 0..n {
                let Some(l) = lines.next() else {
                    return fail("the file ends inside NPOIN=");
                };
                let x: Vec<f64> = l
                    .split_whitespace()
                    .take(d)
                    .map(|s| s.parse::<f64>())
                    .collect::<Result<_, _>>()
                    .map_err(|_| {
                        HandoffError(format!("line {}: a point needs {d} numbers", lines.number))
                    })?;
                if x.len() != d || x.iter().any(|c| !c.is_finite()) {
                    return fail(format!(
                        "line {}: a point needs {d} finite numbers",
                        lines.number
                    ));
                }
                points.push(Vec3::new(x[0], x[1], if d == 3 { x[2] } else { 0.0 }));
            }
            seen_points = true;
        } else if let Some(v) = keyword(line, "NMARK") {
            let n = count(v, "NMARK", at, left)?;
            for _ in 0..n {
                let (Some(tag), Some(elems)) = (lines.next(), lines.next()) else {
                    return fail("the file ends inside NMARK=");
                };
                let Some(name) = keyword(tag, "MARKER_TAG") else {
                    return fail(format!("line {}: MARKER_TAG= expected", lines.number - 1));
                };
                let Some(m) = keyword(elems, "MARKER_ELEMS") else {
                    return fail(format!("line {}: MARKER_ELEMS= expected", lines.number));
                };
                let m = count(
                    m,
                    "MARKER_ELEMS",
                    lines.number,
                    total.saturating_sub(lines.number),
                )?;
                let mut es = Vec::with_capacity(m);
                for _ in 0..m {
                    let Some(l) = lines.next() else {
                        return fail("the file ends inside a marker");
                    };
                    es.push(element(l, lines.number)?);
                }
                markers.push((name.to_string(), es));
            }
        } else {
            return fail(format!("line {at}: '{line}' is no SU2 section"));
        }
    }
    let Some(ndime) = ndime else {
        return fail("the file has no NDIME=");
    };
    if !seen_points || elements.is_empty() {
        return fail("the file needs NELEM= and NPOIN= sections with entries");
    }
    let np = points.len();
    let check = |e: &Element, np: usize| -> Result<(), HandoffError> {
        if let Some(v) = e.nodes.iter().find(|&&v| v >= np) {
            return fail(format!(
                "node {v} of an element is not one of the {np} nodes"
            ));
        }
        Ok(())
    };
    for e in elements.iter().chain(markers.iter().flat_map(|(_, es)| es)) {
        check(e, np)?;
    }
    let mut patches: Vec<Patch> = markers
        .iter()
        .map(|(name, _)| Patch {
            name: crate::handoff::handoff_name(name),
            source_name: None,
            role: PatchRole::from_name(name),
        })
        .collect();
    let zones = vec!["fluid".to_string()];
    let mut cells = Vec::with_capacity(elements.len());
    let mut boundary: Vec<(Vec<usize>, usize)> = Vec::new();
    if ndime == 3 {
        for (c, e) in elements.iter().enumerate() {
            if !matches!(e.kind, TETRAHEDRON | HEXAHEDRON | PRISM | PYRAMID) {
                return fail(format!("element {c}: type {} is not a 3D cell", e.kind));
            }
            cells.push(
                CellFaces {
                    faces: cell_rings(e.kind, &e.nodes),
                    zone: 0,
                }
                .outward(&points),
            );
        }
        for (b, (name, es)) in markers.iter().enumerate() {
            for e in es {
                if e.kind != TRIANGLE && e.kind != QUADRILATERAL {
                    return fail(format!(
                        "marker '{name}': element type {} is not a face of a 3D mesh",
                        e.kind
                    ));
                }
                boundary.push((e.nodes.clone(), b));
            }
        }
    } else {
        let t = match thickness {
            Some(t) if t > 0.0 && t.is_finite() => t,
            Some(t) => return fail(format!("thickness must be a positive number, not {t}")),
            None => {
                return fail(
                    "a 2D SU2 mesh needs `thickness`, the layer thickness FoehnCraft extrudes it with (its mesh.thickness)",
                );
            }
        };
        let top: Vec<Vec3> = points.iter().map(|p| Vec3::new(p.x, p.y, t)).collect();
        points.extend(top);
        let zmin = patches.len();
        let zmax = zmin + 1;
        for (name, _) in &markers {
            if name == "zmin" || name == "zmax" {
                return fail(format!(
                    "marker '{name}' has the name of an extruded plane (zmin, zmax)"
                ));
            }
        }
        for name in ["zmin", "zmax"] {
            patches.push(Patch {
                name: name.to_string(),
                source_name: None,
                role: PatchRole::Symmetry,
            });
        }
        for (c, e) in elements.iter().enumerate() {
            let kind = match e.kind {
                TRIANGLE => PRISM,
                QUADRILATERAL => HEXAHEDRON,
                k => return fail(format!("element {c}: type {k} is not a 2D cell")),
            };
            let mut v = e.nodes.clone();
            v.extend(e.nodes.iter().map(|&a| a + np));
            cells.push(
                CellFaces {
                    faces: cell_rings(kind, &v),
                    zone: 0,
                }
                .outward(&points),
            );
            boundary.push((e.nodes.clone(), zmin));
            boundary.push((e.nodes.iter().map(|&a| a + np).collect(), zmax));
        }
        for (b, (name, es)) in markers.iter().enumerate() {
            for e in es {
                if e.kind != LINE {
                    return fail(format!(
                        "marker '{name}': element type {} is not an edge of a 2D mesh",
                        e.kind
                    ));
                }
                let (a, c) = (e.nodes[0], e.nodes[1]);
                boundary.push((vec![a, c, c + np, a + np], b));
            }
        }
    }
    HandoffMesh::from_cells(points, cells, zones, &boundary, patches)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two quadrilaterals side by side, extruded.
    const TWO_QUADS: &str = "% two cells\nNDIME= 2\nNELEM= 2\n9 0 1 4 3 0\n9 1 2 5 4 1\nNPOIN= 6\n0 0 0\n1 0 1\n2 0 2\n0 1 3\n1 1 4\n2 1 5\nNMARK= 2\nMARKER_TAG= wall\nMARKER_ELEMS= 4\n3 0 1\n3 1 2\n3 4 3\n3 5 4\nMARKER_TAG= ends\nMARKER_ELEMS= 2\n3 3 0\n3 2 5\n";

    #[test]
    fn a_2d_file_is_extruded_in_file_order() {
        assert!(sniff(TWO_QUADS.as_bytes()));
        let m = read(TWO_QUADS.as_bytes(), Some(0.5)).unwrap();
        assert_eq!(m.cell_count(), 2);
        let v = m.cell_volumes();
        assert!((v[0].0 - 0.5).abs() < 1e-15 && (v[1].0 - 0.5).abs() < 1e-15);
        // cell 1 is the second element of the file
        assert!((v[1].1.x - 1.5).abs() < 1e-15 && (v[1].1.z - 0.25).abs() < 1e-15);
        assert_eq!(m.patches.len(), 4);
    }

    #[test]
    fn broken_files_end_in_errors() {
        assert!(read(TWO_QUADS.as_bytes(), None).is_err());
        assert!(read(b"NDIME= 2\nNELEM= 99\n9 0 1 2 3\n", Some(1.0)).is_err());
        assert!(
            read(
                b"NDIME= 2\nNELEM= 1\n9 0 1 2 7\nNPOIN= 3\n0 0\n1 0\n1 1\n",
                Some(1.0)
            )
            .is_err()
        );
        assert!(read(b"NDIME= 4\n", Some(1.0)).is_err());
        assert!(read(b"\xff\xfe", Some(1.0)).is_err());
        assert!(!sniff(b"\x89HDF\r\n"));
    }
}
