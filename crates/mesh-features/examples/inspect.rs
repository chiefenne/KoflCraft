//! Runs the three steps on an STL and prints what they find.
//!
//! ```sh
//! cargo run --release -p mesh-features --example inspect -- model.stl CELL_SIZE [MIN_SIZE] [lines.vtk]
//! ```
//!
//! `CELL_SIZE` is the cell size of the mesh (uniform here), `MIN_SIZE`
//! the smallest cell allowed in a gap. With a fourth argument the lines
//! are written as a legacy VTK file (cell data `class`: 1 keep, 2 relax;
//! `reason`: the code of `Reason`) for a look in MurmelCraft or ParaView.
//! The thin gaps it would cap are tried and printed;
//! `INSPECT_ALL_GAPS=1` tries every gap narrower than a cell, and
//! `INSPECT_CAPPED=FILE.stl` writes the surface with the caps.

use mesh_features::{
    Action, CellSize, Class, DetectOptions, Kind, ProposeOptions, SmallOptions, Surface, detect,
    propose, small_features,
};
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;

type Triangles = (Vec<[f64; 3]>, Vec<[u32; 3]>);

fn read_stl(bytes: &[u8]) -> Result<Triangles, String> {
    let mut corners: Vec<[f64; 3]> = Vec::new();
    let binary = bytes.len() >= 84 && {
        let count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
        bytes.len() == 84 + 50 * count
    };
    if binary {
        for facet in bytes[84..].as_chunks::<50>().0 {
            for k in 0..3 {
                let mut p = [0.0; 3];
                for (c, slot) in p.iter_mut().enumerate() {
                    let at = 12 + 12 * k + 4 * c;
                    *slot = f64::from(f32::from_le_bytes([
                        facet[at],
                        facet[at + 1],
                        facet[at + 2],
                        facet[at + 3],
                    ]));
                }
                corners.push(p);
            }
        }
    } else {
        let text = String::from_utf8_lossy(bytes);
        for line in text.lines() {
            let mut words = line.split_ascii_whitespace();
            if words
                .next()
                .is_some_and(|w| w.eq_ignore_ascii_case("vertex"))
            {
                let mut p = [0.0; 3];
                for slot in &mut p {
                    *slot = words
                        .next()
                        .and_then(|w| w.parse().ok())
                        .ok_or_else(|| format!("bad vertex line: {line}"))?;
                }
                corners.push(p);
            }
        }
    }
    if corners.is_empty() || !corners.len().is_multiple_of(3) {
        return Err("no facets".into());
    }
    let mut index: HashMap<[u64; 3], u32> = HashMap::new();
    let mut points = Vec::new();
    let mut triangles = Vec::with_capacity(corners.len() / 3);
    for facet in corners.as_chunks::<3>().0 {
        let mut t = [0u32; 3];
        for (slot, p) in t.iter_mut().zip(facet) {
            let key = p.map(|c| (c + 0.0).to_bits());
            *slot = *index.entry(key).or_insert_with(|| {
                points.push(*p);
                (points.len() - 1) as u32
            });
        }
        triangles.push(t);
    }
    Ok((points, triangles))
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (Some(path), Some(cell)) = (
        args.first(),
        args.get(1).and_then(|s| s.parse::<f64>().ok()),
    ) else {
        return Err("usage: inspect MODEL.stl CELL_SIZE [MIN_SIZE] [LINES.vtk]".into());
    };
    let min_size = args
        .get(2)
        .and_then(|s| s.parse::<f64>().ok())
        .unwrap_or(cell / 8.0);
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    let (points, triangles) = read_stl(&bytes)?;
    let clock = std::time::Instant::now();
    let surface = Surface::new(points, triangles).map_err(|e| e.to_string())?;
    let detection = detect(&surface, &DetectOptions::default(), None);
    let size = CellSize::Uniform(cell);
    let proposal = propose(&surface, &detection, size, None, &ProposeOptions::default());
    let t_lines = clock.elapsed();
    let small = small_features(
        &surface,
        &proposal,
        size,
        &SmallOptions {
            min_size,
            ..SmallOptions::default()
        },
    );
    let t_all = clock.elapsed();

    println!(
        "triangles {}  cell {cell}  min size {min_size}",
        surface.triangles.len()
    );
    println!(
        "candidate lines {} ({} continued along weak edges), {:.3} s; small features {:.3} s more",
        detection.lines.len(),
        detection.continued,
        t_lines.as_secs_f64(),
        (t_all - t_lines).as_secs_f64()
    );
    let mut by_reason: BTreeMap<(u8, &str), (usize, f64)> = BTreeMap::new();
    for (line, mark) in proposal.lines.iter().zip(&proposal.marks) {
        let entry = by_reason
            .entry((mark.class as u8, mark.reason.text()))
            .or_default();
        entry.0 += 1;
        entry.1 += line.length;
    }
    for ((class, reason), (count, length)) in by_reason {
        let class = if class == Class::Keep as u8 {
            "keep "
        } else {
            "relax"
        };
        println!("  {class}  {count:5} lines  {length:9.1} long  {reason}");
    }
    if std::env::var_os("INSPECT_LINES").is_some() {
        for (i, (l, m)) in proposal.lines.iter().zip(&proposal.marks).enumerate() {
            let p = surface.points[l.points[l.points.len() / 2] as usize];
            println!(
                "  line {i}: {:?} {:?} length {:.1} turn {:.0}/{:.0}/{:.0} weak {:.2} closed {} ends {:?} at ({:.1}, {:.1}, {:.1})",
                m.class,
                m.reason,
                l.length,
                l.turn_min,
                l.turn_mean,
                l.turn_max,
                l.weak,
                l.closed,
                l.ends,
                p[0],
                p[1],
                p[2]
            );
        }
    }
    let mut by_kind: BTreeMap<String, (usize, f64)> = BTreeMap::new();
    for f in &small {
        let kind = match f.kind {
            Kind::ShortLine => "short line",
            Kind::LooseSharpLine => "loose line",
            Kind::NarrowFace => "narrow face",
            Kind::ThinGap => "thin gap",
            Kind::ThinWall => "thin wall",
        };
        let action = match f.action {
            Action::Relax => "relax",
            Action::Resolve { .. } => "resolve",
            Action::Stop => "STOP",
            Action::Cap => "cap",
        };
        let entry = by_kind
            .entry(format!("{kind:11}  {action:7}"))
            .or_insert((0, f64::INFINITY));
        entry.0 += 1;
        entry.1 = entry.1.min(f.size);
    }
    for (key, (count, smallest)) in by_kind {
        println!("  small  {key}  {count:4}  smallest {smallest:.3}");
    }
    for (i, f) in small.iter().enumerate() {
        if matches!(f.kind, Kind::ThinGap | Kind::ThinWall) {
            println!(
                "  #{i} {:?} {:.3} at ({:.1}, {:.1}, {:.1}) area {:.1} {:?}",
                f.kind, f.size, f.location[0], f.location[1], f.location[2], f.area, f.action
            );
        }
    }

    let gaps: Vec<_> = small
        .iter()
        .filter(|f| f.kind == Kind::ThinGap && f.size < f.cell)
        .filter(|f| f.action == Action::Cap || std::env::var_os("INSPECT_ALL_GAPS").is_some())
        .map(|f| (f.location, f.size))
        .collect();
    let capping = mesh_features::cap_gaps(&surface, &gaps, &mesh_features::CapOptions::default())
        .map_err(|e| e.to_string())?;
    // INSPECT_CAPPED=FILE.stl: the surface with the caps, as binary STL
    if let Some(file) = std::env::var_os("INSPECT_CAPPED") {
        let capped = mesh_features::apply_caps(&capping);
        let mut stl = vec![0u8; 80];
        stl.extend((capped.triangles.len() as u32).to_le_bytes());
        for t in &capped.triangles {
            stl.extend([0u8; 12]);
            for &p in t {
                for c in capped.points[p as usize] {
                    stl.extend((c as f32).to_le_bytes());
                }
            }
            stl.extend([0u8; 2]);
        }
        std::fs::write(&file, stl).map_err(|e| e.to_string())?;
    }
    for (g, cap) in gaps.iter().zip(&capping.caps) {
        match cap {
            Ok(c) => println!(
                "  cap at ({:.1}, {:.1}, {:.1}) width {:.3}: {} triangles out ({:.2}), {} in ({:.2})",
                g.0[0],
                g.0[1],
                g.0[2],
                c.width,
                c.removed.len(),
                c.removed_area,
                c.added.len(),
                c.added_area
            ),
            Err(why) => println!(
                "  no cap at ({:.1}, {:.1}, {:.1}): {why:?}",
                g.0[0], g.0[1], g.0[2]
            ),
        }
    }
    if let Some(out) = args.get(3) {
        let mut vtk =
            String::from("# vtk DataFile Version 3.0\nfeature lines\nASCII\nDATASET POLYDATA\n");
        let _ = writeln!(vtk, "POINTS {} double", surface.points.len());
        for p in &surface.points {
            let _ = writeln!(vtk, "{} {} {}", p[0], p[1], p[2]);
        }
        let total: usize = proposal.lines.iter().map(|l| l.points.len() + 1).sum();
        let _ = writeln!(vtk, "LINES {} {total}", proposal.lines.len());
        for l in &proposal.lines {
            let _ = write!(vtk, "{}", l.points.len());
            for p in &l.points {
                let _ = write!(vtk, " {p}");
            }
            vtk.push('\n');
        }
        let _ = writeln!(
            vtk,
            "CELL_DATA {}\nSCALARS class int 1\nLOOKUP_TABLE default",
            proposal.lines.len()
        );
        for m in &proposal.marks {
            let _ = writeln!(vtk, "{}", m.class as u8);
        }
        vtk.push_str("SCALARS reason int 1\nLOOKUP_TABLE default\n");
        for m in &proposal.marks {
            let _ = writeln!(vtk, "{}", m.reason.code());
        }
        std::fs::write(out, vtk).map_err(|e| format!("{out}: {e}"))?;
    }
    Ok(())
}
