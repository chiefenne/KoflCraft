//! Import of an ICEM CFD hexa blocking (`.blk`, text, ICEM CFD 14) into a
//! block topology (`koflcraft.block-topology`), with the families of the
//! surfaces, curves and points of its geometry file (`.tin`) for the
//! patches.
//!
//! ICEM CFD publishes no description of the `.blk` layout. The rules used
//! here were read from the maintainer's own blocking files (the draft tube,
//! runner, cone and distributor of a turbine) and are written down
//! with their evidence in `research/icem-blk-format.md`; no ICEM CFD code
//! or program was used (maintainer's card of 2026-12-19). Everything that
//! is specific to ICEM CFD stays in this module; the topology it writes
//! uses only KoflCraft's own laws (`growth`, BS-06).
//!
//! What is read:
//!
//! - `FAMILIES`: the family names, numbered from 1 in the order listed.
//! - `GRID d n { coordinate count }`: the index planes of index direction
//!   `d`; `count` is the number of nodes of the interval that starts at
//!   that plane, so the interval has `count − 1` cells.
//! - `NODES`: one vertex per line, `x y z type entity id x 0 { i j k … }`
//!   then for a node on a surface `- surface:u,v`. `type` 0 is a node on a
//!   prescribed point (`entity` its number in `PREPOINTS`), 1 on a curve
//!   (`entity` the number of a composite curve), 2 on a surface (its
//!   number in `SURFACE_PARAMS` after the `-`), 3 a free node.
//! - `SUPERBLOCKS`: `{ id n₁ n₂ n₃ family d:k:o … { nodes } … }`. A super
//!   block spans `n₁ × n₂ × n₃` vertices along its three local axes; each
//!   `d:k:o` names one interval `k` of index direction `d` (consecutive
//!   entries of one direction belong to one axis), and the vertices are
//!   listed with the first axis fastest. `family` −1 is a dead block
//!   (outside the domain), else the family's number.
//! - `EDGE_RATIOS`: per edge `a b sp₁ r₁ sp₂ r₂ c₇ c₈ max`: the first
//!   cell (0: free) and ratio at `a`, the same at `b`, two numbers whose
//!   meaning is not known (reported, not used), a first or last cell of 1e9
//!   or more (ICEM's "not set") and the largest cell
//!   (0 or ≥ 1e9: none). An edge listed as `a b spline n` is followed by
//!   `n` table rows whose meaning is not known; it is imported with even
//!   cells and named in the report (maintainer's card: growth for now).

use std::collections::{BTreeMap, HashMap};

use mesh_io::handoff::PatchRole;
use serde_json::{Value, json};

use crate::block::{
    BlockFile, CurveFile, DistributionFile, EdgeFile, PatchFile, TOPOLOGY_FORMAT,
    TOPOLOGY_PLAIN_VERSION, TopologyFile,
};
use crate::icem_curves;
use crate::icem_repair::{self, FACES as BLOCK_FACES, Freedom};
use crate::{EngineError, ErrorCode};

/// Format name of the import report.
pub const IMPORT_FORMAT: &str = "koflcraft.icem-import";

fn bad(message: impl std::fmt::Display) -> EngineError {
    EngineError::new(ErrorCode::UnsupportedFormat, message)
}

/// The body between the braces that follow the line starting with `name`.
fn section<'a>(text: &'a str, name: &str) -> Option<(&'a str, &'a str)> {
    let mut at = 0;
    for line in text.split_inclusive('\n') {
        let start = at;
        at += line.len();
        let t = line.trim_end();
        if t == name || t.starts_with(&format!("{name} ")) {
            let rest = &text[at..];
            let open = rest.find('{')?;
            if !rest[..open].trim().is_empty() {
                return None;
            }
            let body_start = at + open + 1;
            let mut depth = 1usize;
            for (k, c) in text[body_start..].char_indices() {
                match c {
                    '{' => depth += 1,
                    '}' => {
                        depth -= 1;
                        if depth == 0 {
                            return Some((
                                &text[start..start + t.len()],
                                &text[body_start..body_start + k],
                            ));
                        }
                    }
                    _ => {}
                }
            }
            return None;
        }
    }
    None
}

#[derive(Clone, Debug)]
struct Node {
    p: [f64; 3],
    kind: u8,
    entity: usize,
}

#[derive(Clone, Debug)]
struct Ratio {
    sp: [f64; 2],
    r: [f64; 2],
    unknown: [f64; 2],
    max: f64,
}

/// What the `.tin` says: the family of each surface, curve and point by
/// name, and how many surfaces each family has.
#[derive(Default)]
struct Geometry {
    surfaces: HashMap<String, String>,
    curves: HashMap<String, String>,
    points: HashMap<String, String>,
}

fn key_after<'a>(tokens: &[&'a str], key: &str) -> Option<&'a str> {
    tokens
        .iter()
        .position(|t| *t == key)
        .and_then(|i| tokens.get(i + 1).copied())
}

fn read_tin(text: &str) -> Geometry {
    let mut g = Geometry::default();
    for line in text.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        let (Some(name), Some(family)) = (key_after(&t, "name"), key_after(&t, "family")) else {
            continue;
        };
        let map = match t.first() {
            Some(&"define_surface") => &mut g.surfaces,
            Some(&"define_curve") => &mut g.curves,
            Some(&"prescribed_point") => &mut g.points,
            _ => continue,
        };
        map.insert(name.to_string(), family.to_string());
    }
    g
}

fn number<T: std::str::FromStr>(t: &str, what: &str) -> Result<T, EngineError> {
    t.parse()
        .map_err(|_| bad(format!("{what}: `{t}` is not a number")))
}

/// Read an ICEM CFD blocking and the families of its geometry into a
/// block topology, with the report of what was read and decided.
/// Coordinates and cell sizes are multiplied by `scale` (ICEM CFD files
/// carry no unit).
pub fn import(
    blk: &str,
    tin: Option<&str>,
    scale: f64,
) -> Result<(TopologyFile, Value), EngineError> {
    if !(scale.is_finite() && scale > 0.0) {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "scale must be positive",
        ));
    }
    let blk = blk.replace('\r', "");
    if !blk.starts_with("# blocking file written by ICEM CFD") {
        return Err(bad(
            "not an ICEM CFD blocking file (the first line names none)",
        ));
    }
    let version = blk
        .lines()
        .next()
        .and_then(|l| l.rsplit("version ").next())
        .unwrap_or("")
        .trim()
        .to_string();
    let geometry = tin
        .map(|t| read_tin(&t.replace('\r', "")))
        .unwrap_or_default();

    // families, numbered from 1
    let families: Vec<String> = section(&blk, "FAMILIES")
        .ok_or_else(|| bad("no FAMILIES section"))?
        .1
        .lines()
        .filter_map(|l| l.split_whitespace().next().map(str::to_string))
        .collect();

    // index planes: count of nodes of the interval starting at each plane
    let mut grids: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut coords: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let lines: Vec<&str> = blk.lines().collect();
    for (i, l) in lines.iter().enumerate() {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() == 3 && t[0] == "GRID" {
            let d: usize = number(t[1], "GRID direction")?;
            let n: usize = number(t[2], "GRID planes")?;
            if lines.get(i + 1).map(|s| s.trim()) != Some("{") || i + 2 + n > lines.len() {
                return Err(bad(format!("GRID {d}: {n} planes are not in the file")));
            }
            let mut counts = Vec::with_capacity(n);
            let mut at = Vec::with_capacity(n);
            for row in &lines[i + 2..i + 2 + n] {
                let r: Vec<&str> = row.split_whitespace().collect();
                if r.len() != 2 {
                    return Err(bad(format!(
                        "GRID {d}: the row `{row}` is not `coordinate count`"
                    )));
                }
                counts.push(number(r[1], "GRID count")?);
                at.push(number::<f64>(r[0], "GRID coordinate")?);
            }
            grids.insert(d, counts);
            coords.insert(d, at);
        }
    }
    let cells_of = |d: usize, k: usize| -> Result<usize, EngineError> {
        let c = grids
            .get(&d)
            .and_then(|g| g.get(k))
            .ok_or_else(|| bad(format!("interval {d}:{k} is not in the GRID sections")))?;
        if *c < 2 {
            return Err(bad(format!("interval {d}:{k} has {c} nodes")));
        }
        Ok(c - 1)
    };

    // vertices
    let mut nodes: HashMap<usize, Node> = HashMap::new();
    for l in section(&blk, "NODES")
        .ok_or_else(|| bad("no NODES section"))?
        .1
        .lines()
    {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() < 6 {
            continue;
        }
        let p = [number(t[0], "x")?, number(t[1], "y")?, number(t[2], "z")?];
        let kind: u8 = number(t[3], "node type")?;
        let id: usize = number(t[5], "node number")?;
        // on a surface the entity field can be negative and means nothing
        let mut entity: usize = if kind == 2 {
            0
        } else {
            number(t[4], "node entity")?
        };
        if kind == 2 {
            // a node on a surface names it after the index tuple; some name none
            let after = l.rsplit('}').next().unwrap_or("");
            entity = after
                .split_whitespace()
                .nth(1)
                .and_then(|s| s.split(':').next())
                .and_then(|s| s.parse().ok())
                .unwrap_or(usize::MAX);
        }
        if nodes.insert(id, Node { p, kind, entity }).is_some() {
            return Err(bad(format!("node {id} is listed twice")));
        }
    }

    let mut composite: HashMap<usize, Vec<String>> = HashMap::new();
    if let Some((_, body)) = section(&blk, "COMPOSITE_CURVES") {
        let mut current: Option<usize> = None;
        for l in body.lines() {
            let t: Vec<&str> = l.split_whitespace().collect();
            if t.last() == Some(&"{") && t.len() >= 3 {
                current = t[0].parse().ok();
            } else if t.first() == Some(&"}") {
                current = None;
            } else if let (Some(c), Some(name)) = (current, t.first()) {
                composite.entry(c).or_default().push(name.to_string());
            }
        }
    }
    // edge curves: `a b 0 { 1 id 0 1 }` ties an edge to a composite curve
    let mut edge_curve: HashMap<(usize, usize), usize> = HashMap::new();
    if let Some((_, body)) = section(&blk, "EDGE_CURVES") {
        let mut last: Option<(usize, usize)> = None;
        let mut inside = false;
        for l in body.lines() {
            let t: Vec<&str> = l.split_whitespace().collect();
            match t.as_slice() {
                [] => {}
                ["{"] => inside = true,
                ["}"] => inside = false,
                [a, z, _] if !inside => {
                    last = a.parse().ok().zip(z.parse().ok());
                }
                [_, c, ..] if inside => {
                    if let (Some((a, z)), Ok(c)) = (last, c.parse::<usize>()) {
                        edge_curve.entry((a.min(z), a.max(z))).or_insert(c);
                    }
                }
                _ => {}
            }
        }
    }
    let tin_curves = tin
        .map(|t| icem_curves::read_curves(&t.replace('\r', "")))
        .unwrap_or_default();
    let mut composite_poly: HashMap<usize, Vec<[f64; 3]>> = HashMap::new();
    for (id, names) in &composite {
        let members: Vec<&Vec<[f64; 3]>> = names.iter().filter_map(|n| tin_curves.get(n)).collect();
        if members.len() == names.len() && !members.is_empty() {
            composite_poly.insert(*id, icem_curves::join(&members));
        }
    }
    // blocks
    let sb = section(&blk, "SUPERBLOCKS")
        .ok_or_else(|| bad("no SUPERBLOCKS section"))?
        .1;
    let spaced = sb.replace('{', " { ").replace('}', " } ");
    let tokens: Vec<&str> = spaced.split_whitespace().collect();
    struct Block {
        corners: [usize; 8],
        cells: [usize; 3],
        family: String,
    }
    let mut blocks: Vec<Block> = Vec::new();
    let (mut dead, mut supers, mut placed) = (0usize, 0usize, 0usize);
    let mut parts: Vec<icem_repair::Part> = Vec::new();
    let mut i = 0;
    while i < tokens.len() {
        if tokens[i] != "{" {
            return Err(bad(format!(
                "SUPERBLOCKS: `{}` where a block starts",
                tokens[i]
            )));
        }
        i += 1;
        let mut head = Vec::new();
        while i < tokens.len() && tokens[i] != "{" {
            head.push(tokens[i]);
            i += 1;
        }
        i += 1;
        let mut list = Vec::new();
        while i < tokens.len() && tokens[i] != "}" {
            list.push(number::<usize>(tokens[i], "block vertex")?);
            i += 1;
        }
        i += 1;
        // the rest of the block (numbers, and for a split block a second
        // `{ … }` list, meaning not known) up to the brace that closes it
        let mut depth = 1;
        while i < tokens.len() && depth > 0 {
            match tokens[i] {
                "{" => depth += 1,
                "}" => depth -= 1,
                _ => {}
            }
            i += 1;
        }
        supers += 1;
        if head.len() < 8 {
            return Err(bad(format!(
                "SUPERBLOCKS: the block `{}` is too short",
                head.join(" ")
            )));
        }
        let id = head[0];
        let dims = [
            number::<usize>(head[1], "block size")?,
            number(head[2], "block size")?,
            number(head[3], "block size")?,
        ];
        let family: i64 = number(head[4], "block family")?;
        // the intervals come axis after axis, `dims[a] - 1` of them on axis a
        // (the direction numbers of the intervals differ within one axis)
        let mut intervals: Vec<(usize, usize)> = Vec::new();
        for r in &head[5..] {
            let p: Vec<&str> = r.split(':').collect();
            if p.len() != 3 {
                return Err(bad(format!("block {id}: `{r}` is not d:k:o")));
            }
            intervals.push((number(p[0], "direction")?, number(p[1], "interval")?));
        }
        if dims.contains(&0) || intervals.len() != dims.iter().map(|d| d - 1).sum::<usize>() {
            return Err(bad(format!(
                "block {id}: its intervals do not span {dims:?} vertices"
            )));
        }
        let axes: Vec<Vec<(usize, usize)>> = {
            let mut at = 0;
            dims.iter()
                .map(|d| {
                    at += d - 1;
                    intervals[at - (d - 1)..at].to_vec()
                })
                .collect()
        };
        if list.len() != dims[0] * dims[1] * dims[2] {
            return Err(bad(format!(
                "block {id}: {} vertices listed, {} expected",
                list.len(),
                dims[0] * dims[1] * dims[2]
            )));
        }
        if family < 0 {
            dead += 1;
            continue;
        }
        let name = usize::try_from(family)
            .ok()
            .and_then(|f| f.checked_sub(1))
            .and_then(|f| families.get(f))
            .ok_or_else(|| bad(format!("block {id}: family {family} is not listed")))?
            .clone();
        let params: Vec<Vec<f64>> = axes
            .iter()
            .map(|ax| {
                let mut t = vec![0.0];
                for &(d, k) in ax {
                    // the interval's length in index space (ICEM places split
                    // vertices there); its cells when that is not known
                    let len = coords
                        .get(&d)
                        .and_then(|c| Some((c.get(k + 1)? - c.get(k)?).abs()))
                        .filter(|l| *l > 0.0)
                        .unwrap_or(cells_of(d, k).unwrap_or(1) as f64);
                    t.push(t.last().copied().unwrap_or(0.0) + len);
                }
                let total = t.last().copied().unwrap_or(1.0).max(1.0);
                t.iter().map(|x| x / total).collect()
            })
            .collect();
        placed += place_missing(
            &mut nodes,
            &list,
            dims,
            &params,
            &Curves {
                tied: &edge_curve,
                polylines: &composite_poly,
            },
            id,
        )?;
        parts.push(icem_repair::Part {
            list: list.clone(),
            edges: lattice_edges(dims),
            first: blocks.len(),
            blocks: (dims[0] - 1) * (dims[1] - 1) * (dims[2] - 1),
            layout: format!(
                "{name} {dims:?} {:?}",
                axes.iter()
                    .flatten()
                    .map(|&(d, k)| cells_of(d, k))
                    .collect::<Result<Vec<_>, _>>()?
            ),
        });
        let at = |a: usize, b: usize, c: usize| list[a + dims[0] * (b + dims[1] * c)];
        for c in 0..dims[2] - 1 {
            for b in 0..dims[1] - 1 {
                for a in 0..dims[0] - 1 {
                    let corners = [
                        at(a, b, c),
                        at(a + 1, b, c),
                        at(a + 1, b + 1, c),
                        at(a, b + 1, c),
                        at(a, b, c + 1),
                        at(a + 1, b, c + 1),
                        at(a + 1, b + 1, c + 1),
                        at(a, b + 1, c + 1),
                    ];
                    let (da, ka) = axes[0][a];
                    let (db, kb) = axes[1][b];
                    let (dc, kc) = axes[2][c];
                    let cells = [cells_of(da, ka)?, cells_of(db, kb)?, cells_of(dc, kc)?];
                    blocks.push(Block {
                        corners,
                        cells,
                        family: name.clone(),
                    });
                }
            }
        }
    }
    if blocks.is_empty() {
        return Err(bad("the blocking has no live blocks"));
    }

    // placed vertices on the boundary of the live blocks go onto the nearest
    // surface of the .tin (within half their shortest block edge)
    let mut on_surface: std::collections::BTreeSet<usize> = Default::default();
    let tin_surfaces = tin
        .map(|t| icem_curves::read_surfaces(&t.replace('\r', "")))
        .unwrap_or_default();
    if tin.is_some() {
        let mut count: HashMap<[usize; 4], usize> = HashMap::new();
        for b in &blocks {
            for f in [
                [0, 3, 2, 1],
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [2, 3, 7, 6],
                [0, 4, 7, 3],
                [1, 2, 6, 5],
            ] {
                let mut k = f.map(|i| b.corners[i]);
                k.sort_unstable();
                *count.entry(k).or_default() += 1;
            }
        }
        let mut shortest: HashMap<usize, f64> = HashMap::new();
        for b in &blocks {
            for (p, q) in [
                (0, 1),
                (3, 2),
                (4, 5),
                (7, 6),
                (0, 3),
                (1, 2),
                (4, 7),
                (5, 6),
                (0, 4),
                (1, 5),
                (2, 6),
                (3, 7),
            ] {
                let (x, y) = (b.corners[p], b.corners[q]);
                let l = icem_curves::distance(nodes[&x].p, nodes[&y].p);
                for v in [x, y] {
                    let e = shortest.entry(v).or_insert(f64::INFINITY);
                    *e = e.min(l);
                }
            }
        }
        let mut boundary: Vec<usize> = count
            .iter()
            .filter(|(_, n)| **n == 1)
            .flat_map(|(k, _)| *k)
            .filter(|v| nodes[v].entity == PLACED)
            .collect();
        boundary.sort_unstable();
        boundary.dedup();
        for v in boundary {
            let reach = 0.5 * shortest.get(&v).copied().unwrap_or(0.0);
            if let Some((foot, _)) =
                icem_curves::nearest_on_surfaces(&tin_surfaces, nodes[&v].p, reach)
                && let Some(n) = nodes.get_mut(&v)
            {
                n.p = foot;
                on_surface.insert(v);
            }
        }
    }

    // right-handed blocks: a left-handed one swaps its first two axes
    let lists: Vec<[usize; 8]> = blocks.iter().map(|b| b.corners).collect();
    let mut flipped = 0;
    for (b, left) in blocks
        .iter_mut()
        .zip(icem_repair::left_handed(&lists, |n| nodes[&n].p))
    {
        if left {
            let c = b.corners;
            b.corners = [c[0], c[3], c[2], c[1], c[4], c[7], c[6], c[5]];
            b.cells = [b.cells[1], b.cells[0], b.cells[2]];
            flipped += 1;
        }
        if (0..8).any(|i| (i + 1..8).any(|j| b.corners[i] == b.corners[j])) {
            return Err(bad(
                "a live block has two corners at one vertex (collapsed blocks are not imported yet)",
            ));
        }
    }

    // a guessed vertex that folds a block moves until the block is valid
    let mut held: BTreeMap<usize, usize> = BTreeMap::new();
    for (&(a, z), id) in &edge_curve {
        if composite_poly.contains_key(id) {
            for n in [a, z] {
                // of two curves the vertex is tied to, the lower number
                let c = held.entry(n).or_insert(*id);
                *c = (*c).min(*id);
            }
        }
    }
    let free: BTreeMap<usize, Freedom> = blocks
        .iter()
        .flat_map(|b| b.corners)
        .filter(|n| nodes[n].entity == PLACED)
        .map(|n| {
            let way = match held.get(&n).and_then(|id| composite_poly.get(id)) {
                Some(poly) => Freedom::Curve(poly),
                None if on_surface.contains(&n) => Freedom::Surface,
                None => Freedom::Free,
            };
            (n, way)
        })
        .collect();
    let lists: Vec<[usize; 8]> = blocks.iter().map(|b| b.corners).collect();
    let mut at: HashMap<usize, [f64; 3]> = nodes.iter().map(|(n, v)| (*n, v.p)).collect();
    let tie = |a: usize, z: usize| {
        edge_curve
            .get(&(a.min(z), a.max(z)))
            .and_then(|c| composite_poly.get(c))
            .map(Vec::as_slice)
    };
    let repaired = icem_repair::unfold(&lists, &mut at, &free, &tin_surfaces, tie);
    for n in free.keys() {
        if let (Some(node), Some(p)) = (nodes.get_mut(n), at.get(n)) {
            node.p = *p;
        }
    }

    // the families of the block faces that lie on the geometry:
    // `{ n₁ n₂ family vertices … }`, a sheet of n₁ × n₂ vertices
    let mut face_family: HashMap<[usize; 4], String> = HashMap::new();
    if let Some((_, body)) = section(&blk, "SUPERFACES") {
        for row in body.split('{').skip(1) {
            let v: Vec<i64> = row
                .split('}')
                .next()
                .unwrap_or("")
                .split_whitespace()
                .map(|t| number(t, "SUPERFACES entry"))
                .collect::<Result<_, _>>()?;
            let [n1, n2, family, sheet @ ..] = v.as_slice() else {
                return Err(bad("SUPERFACES: a face is too short"));
            };
            let (n1, n2) = (*n1 as usize, *n2 as usize);
            if n1 < 2 || n2 < 2 || n1.checked_mul(n2) != Some(sheet.len()) {
                return Err(bad(format!(
                    "SUPERFACES: a face of {n1} × {n2} vertices lists {}",
                    sheet.len()
                )));
            }
            let Some(name) = usize::try_from(*family)
                .ok()
                .and_then(|f| f.checked_sub(1))
                .and_then(|f| families.get(f))
            else {
                continue;
            };
            for b in 0..n2 - 1 {
                for a in 0..n1 - 1 {
                    let mut key = [(a, b), (a + 1, b), (a, b + 1), (a + 1, b + 1)]
                        .map(|(a, b)| sheet[a + n1 * b] as usize);
                    key.sort_unstable();
                    face_family.insert(key, name.clone());
                }
            }
        }
    }

    // the surfaces of each family as one
    let by_family: BTreeMap<String, icem_curves::Surface> = {
        let mut of: BTreeMap<String, Vec<&icem_curves::Surface>> = BTreeMap::new();
        for s in &tin_surfaces {
            if let Some(f) = geometry.surfaces.get(&s.name) {
                of.entry(f.clone()).or_default().push(s);
            }
        }
        of.into_iter()
            .map(|(f, s)| (f, icem_curves::joined(&s)))
            .collect()
    };
    // the ways of the edges; one on a face of the geometry goes onto it
    let mut edge_surfaces: HashMap<(usize, usize), std::collections::BTreeSet<&String>> =
        HashMap::new();
    for b in &blocks {
        for f in BLOCK_FACES {
            let q = f.map(|k| b.corners[k]);
            let mut key = q;
            key.sort_unstable();
            if let Some(family) = face_family.get(&key) {
                for k in 0..4 {
                    let (a, z) = (q[k], q[(k + 1) % 4]);
                    edge_surfaces
                        .entry((a.min(z), a.max(z)))
                        .or_default()
                        .insert(family);
                }
            }
        }
    }
    let shape = |at: &HashMap<usize, [f64; 3]>| {
        icem_repair::shape_edges(
            &lists,
            at,
            tie,
            |face| face_family.contains_key(face),
            |a, z| {
                edge_surfaces
                    .get(&(a.min(z), a.max(z)))
                    .into_iter()
                    .flatten()
                    .filter_map(|f| by_family.get(*f))
                    .collect()
            },
        )
    };
    let mut shaped = shape(&at);
    let on_curve = |a: usize, z: usize| tie(a, z).is_some();
    icem_repair::open_corners(&lists, &at, &mut shaped.bends, on_curve);
    let lent = icem_repair::lend(
        &lists,
        &parts,
        &mut at,
        &mut shaped.bends,
        |n| nodes[&n].entity != PLACED,
        on_curve,
    );
    let opened = icem_repair::open_corners(&lists, &at, &mut shaped.bends, on_curve);
    let through = icem_repair::ways_of(&at, &shaped.bends);
    for n in free.keys() {
        if let (Some(node), Some(p)) = (nodes.get_mut(n), at.get(n)) {
            node.p = *p;
        }
    }

    // vertices of the live blocks, in node order
    let mut index: BTreeMap<usize, usize> = BTreeMap::new();
    for b in &blocks {
        for &n in &b.corners {
            if !nodes.contains_key(&n) {
                return Err(bad(format!(
                    "a block names the vertex {n}, which NODES does not list"
                )));
            }
            index.insert(n, 0);
        }
    }
    for (k, v) in index.values_mut().enumerate() {
        *v = k;
    }
    let vertices: Vec<[f64; 3]> = index
        .keys()
        .map(|n| nodes[n].p.map(|x| x * scale))
        .collect();

    // edge laws
    let mut ratios: HashMap<(usize, usize), Ratio> = HashMap::new();
    let mut spline_edges: Vec<[usize; 2]> = Vec::new();
    if let Some((_, body)) = section(&blk, "EDGE_RATIOS") {
        let rows: Vec<&str> = body.lines().filter(|l| !l.trim().is_empty()).collect();
        let mut r = 0;
        while r < rows.len() {
            let t: Vec<&str> = rows[r].split_whitespace().collect();
            r += 1;
            if t.len() == 4 && t[2] == "spline" {
                let n: usize = number(t[3], "spline rows")?;
                spline_edges.push([number(t[0], "edge vertex")?, number(t[1], "edge vertex")?]);
                r += n;
                continue;
            }
            if t.len() != 9 {
                return Err(bad(format!(
                    "EDGE_RATIOS: the row `{}` has {} numbers, not 9",
                    rows[r - 1],
                    t.len()
                )));
            }
            let v: Vec<f64> = t
                .iter()
                .map(|s| number(s, "edge ratio"))
                .collect::<Result<_, _>>()?;
            ratios.insert(
                (v[0] as usize, v[1] as usize),
                Ratio {
                    sp: [v[2], v[4]],
                    r: [v[3], v[5]],
                    unknown: [v[6], v[7]],
                    max: v[8],
                },
            );
        }
    }
    const EDGES: [(usize, usize); 12] = [
        (0, 1),
        (3, 2),
        (4, 5),
        (7, 6),
        (0, 3),
        (1, 2),
        (4, 7),
        (5, 6),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    // An edge without a row (nearly all of them end in a vertex NODES does not
    // list) takes the spacing of the nearest edge opposite to it that has
    // one, in the ratio of the lengths where it is the shorter one; so does
    // an edge with ICEM's spline law, whose table is not understood.
    let own: Vec<(usize, usize)> = ratios.keys().copied().collect();
    let inherited = {
        let places: HashMap<usize, [f64; 3]> = nodes.iter().map(|(n, v)| (*n, v.p)).collect();
        icem_repair::nearest_opposite(&lists, &places, &own)
    };
    let mut taken_over = 0usize;
    for (edge, from) in &inherited {
        let Some(source) = ratios.get(from) else {
            continue;
        };
        let length = |e: &(usize, usize)| icem_curves::distance(nodes[&e.0].p, nodes[&e.1].p);
        let short = (length(edge) / length(from).max(1e-300)).min(1.0);
        let size = |h: f64| if h < 1e9 { h * short } else { h };
        let law = Ratio {
            sp: source.sp.map(size),
            r: source.r,
            unknown: [0.0; 2],
            max: size(source.max),
        };
        taken_over += 1;
        ratios.insert(*edge, law);
    }
    let mut edges: BTreeMap<(usize, usize), EdgeFile> = BTreeMap::new();
    let (mut lowered, mut with_unknown, mut too_long) = (0usize, 0usize, 0usize);
    for b in &blocks {
        for (p, q) in EDGES {
            let (a, z) = (b.corners[p], b.corners[q]);
            let key = (a.min(z), a.max(z));
            if edges.contains_key(&key) {
                continue;
            }
            let (from, to, ratio) = match (ratios.get(&(a, z)), ratios.get(&(z, a))) {
                (Some(r), _) => (a, z, Some(r)),
                (None, Some(r)) => (z, a, Some(r)),
                (None, None) => (a, z, None),
            };
            let mut distribution = None;
            if let Some(ratio) = ratio {
                if ratio.unknown != [0.0, 0.0] {
                    with_unknown += 1;
                }
                let mut end = |k: usize| -> (Option<f64>, Option<f64>) {
                    if ratio.sp[k] > 0.0 && ratio.sp[k] < 1e9 {
                        let r = if ratio.r[k] < 1.0 {
                            lowered += 1;
                            1.0
                        } else {
                            ratio.r[k]
                        };
                        (Some(ratio.sp[k] * scale), Some(r))
                    } else {
                        (None, None)
                    }
                };
                let (first, first_ratio) = end(0);
                let (last, last_ratio) = end(1);
                let largest = (ratio.max > 0.0 && ratio.max < 1e9).then_some(ratio.max * scale);
                let ends = first.unwrap_or(0.0) + last.unwrap_or(0.0);
                let chord = icem_curves::distance(nodes[&from].p, nodes[&to].p) * scale;
                if ends >= chord {
                    // cells longer than the edge: even ones
                    too_long += 1;
                } else if first.is_some() || last.is_some() || largest.is_some() {
                    distribution = Some(DistributionFile::Growth {
                        first,
                        first_ratio,
                        last,
                        last_ratio,
                        largest,
                    });
                }
            }
            let mut curve = CurveFile::Line;
            if let Some(mid) = through.get(&key) {
                let mut through: Vec<[f64; 3]> = mid.iter().map(|p| p.map(|x| x * scale)).collect();
                if from > to {
                    through.reverse();
                }
                curve = CurveFile::Spline { through };
            }
            if distribution.is_none() && matches!(curve, CurveFile::Line) {
                continue;
            }
            edges.insert(
                key,
                EdgeFile {
                    vertices: [index[&from], index[&to]],
                    curve,
                    distribution: distribution.unwrap_or(DistributionFile::Uniform),
                    way: None,
                    must_pass: Vec::new(),
                },
            );
        }
    }
    let live_spline: Vec<[usize; 2]> = spline_edges
        .iter()
        .filter(|[a, z]| index.contains_key(a) && index.contains_key(z))
        .map(|[a, z]| [index[a], index[z]])
        .collect();

    // boundary faces and their families
    let mut seen: HashMap<[usize; 4], (usize, [usize; 4])> = HashMap::new();
    for b in &blocks {
        for f in BLOCK_FACES {
            let face = f.map(|k| b.corners[k]);
            let mut key = face;
            key.sort_unstable();
            seen.entry(key).or_insert((0, face)).0 += 1;
        }
    }
    let surfaces: Vec<String> = section(&blk, "SURFACE_PARAMS")
        .map(|(_, b)| {
            b.lines()
                .filter_map(|l| l.split_whitespace().next().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    let points: Vec<String> = section(&blk, "PREPOINTS")
        .map(|(_, b)| {
            b.lines()
                .filter_map(|l| l.split_whitespace().last().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    // families that hold surfaces: only those name a patch
    let surface_families: std::collections::BTreeSet<&String> =
        geometry.surfaces.values().collect();
    let mut by_count: BTreeMap<&String, usize> = BTreeMap::new();
    for f in geometry.surfaces.values() {
        *by_count.entry(f).or_default() += 1;
    }
    let fallback = by_count
        .iter()
        .max_by_key(|(_, n)| **n)
        .map(|(f, _)| (*f).clone());
    let mut patches: BTreeMap<String, Vec<[usize; 4]>> = BTreeMap::new();
    let (mut from_surfaces, mut from_edges, mut guessed) = (0usize, 0usize, 0usize);
    let (mut from_file, mut from_nearest) = (0usize, 0usize);
    let mut faces: Vec<&(usize, [usize; 4])> = seen.values().filter(|(n, _)| *n == 1).collect();
    faces.sort_by_key(|(_, f)| *f);
    for (_, face) in faces {
        let mut key = *face;
        key.sort_unstable();
        if let Some(family) = face_family.get(&key) {
            from_file += 1;
            patches
                .entry(family.clone())
                .or_default()
                .push(face.map(|n| index[&n]));
            continue;
        }
        let mut votes: BTreeMap<String, usize> = BTreeMap::new();
        for n in face {
            let node = &nodes[n];
            if node.kind == 2
                && let Some(f) = surfaces
                    .get(node.entity)
                    .and_then(|s| geometry.surfaces.get(s))
            {
                *votes.entry(f.clone()).or_default() += 1;
            }
        }
        let decided = if votes.is_empty() {
            // no corner on a surface: the surface its middle lies on, else the
            // families of its curves and points
            let p = face.map(|n| nodes[&n].p);
            let middle = [0, 1, 2].map(|k| p.iter().map(|q| q[k]).sum::<f64>() / 4.0);
            let across = icem_curves::distance(p[0], p[2]).min(icem_curves::distance(p[1], p[3]));
            if let Some(f) = icem_curves::nearest_surface(&tin_surfaces, middle, 0.25 * across)
                .and_then(|(_, _, k)| geometry.surfaces.get(&tin_surfaces[k].name))
            {
                from_nearest += 1;
                patches
                    .entry(f.clone())
                    .or_default()
                    .push(face.map(|n| index[&n]));
                continue;
            }
            for n in face {
                let node = &nodes[n];
                let mut mine: std::collections::BTreeSet<String> = Default::default();
                match node.kind {
                    1 => {
                        for c in composite.get(&node.entity).into_iter().flatten() {
                            if let Some(f) = geometry.curves.get(c) {
                                mine.insert(f.clone());
                            }
                        }
                    }
                    0 => {
                        if let Some(f) =
                            points.get(node.entity).and_then(|p| geometry.points.get(p))
                        {
                            mine.insert(f.clone());
                        }
                    }
                    _ => {}
                }
                for f in mine {
                    if surface_families.contains(&f) {
                        *votes.entry(f).or_default() += 1;
                    }
                }
            }
            "edges"
        } else {
            "surfaces"
        };
        let best = votes.values().copied().max().unwrap_or(0);
        let leaders: Vec<&String> = votes
            .iter()
            .filter(|(_, n)| **n == best && best > 0)
            .map(|(f, _)| f)
            .collect();
        let family = match (leaders.as_slice(), decided) {
            ([one], "surfaces") => {
                from_surfaces += 1;
                (*one).clone()
            }
            ([one], _) => {
                from_edges += 1;
                (*one).clone()
            }
            _ => {
                guessed += 1;
                fallback
                    .clone()
                    .unwrap_or_else(|| "icem_boundary".to_string())
            }
        };
        patches
            .entry(family)
            .or_default()
            .push(face.map(|n| index[&n]));
    }
    let patch_files: Vec<PatchFile> = patches
        .into_iter()
        .map(|(name, faces)| {
            let role = match PatchRole::from_name(&name) {
                PatchRole::Unspecified => PatchRole::Wall,
                r => r,
            };
            PatchFile {
                name,
                role: Some(role),
                faces,
                periodic: None,
            }
        })
        .collect();

    let cells: usize = blocks
        .iter()
        .map(|b| b.cells.iter().product::<usize>())
        .sum();
    let mut domains: BTreeMap<String, usize> = BTreeMap::new();
    for b in &blocks {
        *domains.entry(b.family.clone()).or_default() += 1;
    }
    let file = TopologyFile {
        format: TOPOLOGY_FORMAT.into(),
        format_version: TOPOLOGY_PLAIN_VERSION.into(),
        vertices,
        ties: Default::default(),
        edges: edges.into_values().collect(),
        blocks: blocks
            .iter()
            .map(|b| BlockFile {
                vertices: b.corners.map(|n| index[&n]),
                cells: b.cells,
                domain: b.family.to_lowercase(),
                name: None,
            })
            .collect(),
        patches: patch_files,
        surfaces: Vec::new(),
        junctions: Vec::new(),
        interfaces: Vec::new(),
        revolutions: Vec::new(),
        reference: None,
        zones: Vec::new(),
        proposal: None,
        units: None,
        meshes: Vec::new(),
        exact: Vec::new(),
    };
    let mut notes = vec![
        "block edges follow the curves of the .tin they are tied to and the surfaces of their faces; the inside of a wall face is interpolated from its edges, not projected onto the surface".to_string(),
    ];
    if tin.is_none() {
        notes.push("no .tin given: every boundary face is in one patch".into());
    }
    if guessed > 0 {
        notes.push(format!(
            "{guessed} boundary faces had no clear family from their corners and went to {}; check them with block.list and move them with block.set_patch",
            fallback.as_deref().unwrap_or("icem_boundary")
        ));
    }
    if !live_spline.is_empty() {
        notes.push(format!(
            "{} edges use the ICEM spline law, whose table is not understood: they take the spacing of an opposite edge, or even cells when none has one",
            live_spline.len()
        ));
    }
    if lowered > 0 {
        notes.push(format!(
            "{lowered} edge ends had a ratio below 1, imported as 1"
        ));
    }
    if flipped > 0 {
        notes.push(format!(
            "{flipped} left-handed blocks had their first two axes swapped"
        ));
    }
    if placed > 0 {
        notes.push(format!(
            "{placed} block vertices have no position in NODES (they lie on lines of a split block); \
             each was placed by smoothing between the vertices of its block that have one (a guess)"
        ));
    }
    if lent.moved > 0 {
        notes.push(format!(
            "{} of the guessed vertices took their place from another copy of their part (blocks that repeat around an axis), because a block at them folded; the farthest moved {:e}",
            lent.moved,
            lent.farthest * scale
        ));
    }
    let report = json!({
        "format": IMPORT_FORMAT,
        "format_version": "1.0",
        "icem_version": version,
        "scale": scale,
        "super_blocks": supers,
        "dead_super_blocks": dead,
        "vertices_placed_by_interpolation": placed,
        "edges_on_curves": shaped.on_curves,
        "edges_on_surfaces": shaped.on_surfaces,
        "edges_bent_between": shaped.between,
        "placed_vertices_on_surfaces": on_surface.len(),
        "folded_blocks": {"before": repaired.folded[0], "after": opened.folded},
        "placed_vertices_moved": {"count": repaired.moved, "farthest": repaired.farthest * scale},
        "blocks_repaired_from_copies": {"before": lent.folded[0], "after": lent.folded[1], "vertices_moved": lent.moved, "farthest": lent.farthest * scale, "edges": lent.edges},
        "straightened_edges": {"count": opened.straightened, "farthest": opened.off_shape * scale},
        "edges_with_the_spacing_of_an_opposite_edge": taken_over,
        "edges_shorter_than_their_end_cells": too_long,
        "blocks": blocks.len(),
        "domains": domains,
        "cells": cells,
        "vertices": file.vertices.len(),
        "edges_with_laws": file.edges.len(),
        "edge_rows_with_unknown_numbers": with_unknown,
        "spline_edges": live_spline,
        "patches": file.patches.iter().map(|p| json!({"name": p.name, "role": p.role, "faces": p.faces.len()})).collect::<Vec<_>>(),
        "face_families": {"from_file": from_file, "from_surfaces": from_surfaces, "from_nearest_surface": from_nearest, "from_curves_and_points": from_edges, "fallback": guessed},
        "notes": notes,
    });
    Ok((file, report))
}

/// An orthonormal frame: along `t`, then `h` without its part along `t`,
/// then their cross product; `None` when they are parallel.
fn frame(t: [f64; 3], h: [f64; 3]) -> Option<[[f64; 3]; 3]> {
    let norm = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let lt = norm(t);
    if lt < 1e-300 {
        return None;
    }
    let a = t.map(|x| x / lt);
    let d = h[0] * a[0] + h[1] * a[1] + h[2] * a[2];
    let b0 = [0, 1, 2].map(|k| h[k] - d * a[k]);
    let lb = norm(b0);
    if lb < 1e-9 * norm(h).max(1e-300) {
        return None;
    }
    let b = b0.map(|x| x / lb);
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    Some([a, b, c])
}

/// The entity of a vertex the import placed (not listed in `NODES`).
const PLACED: usize = usize::MAX;

/// The curves an edge is tied to (`EDGE_CURVES`) and their polylines.
struct Curves<'a> {
    tied: &'a HashMap<(usize, usize), usize>,
    polylines: &'a HashMap<usize, Vec<[f64; 3]>>,
}

/// The block edges of a superblock of `dims` vertices, by the places of
/// their ends in its vertex list.
fn lattice_edges(dims: [usize; 3]) -> Vec<(usize, usize)> {
    let step = [1, dims[0], dims[0] * dims[1]];
    let count = dims[0] * dims[1] * dims[2];
    (0..count)
        .flat_map(|k| (0..3).map(move |axis| (k, axis)))
        .filter(|&(k, axis)| k / step[axis] % dims[axis] + 1 < dims[axis])
        .map(|(k, axis)| (k, k + step[axis]))
        .collect()
}

/// Block vertices a superblock lists but `NODES` does not (the vertices of a
/// split block): each is placed along its lattice lines, or by the trilinear
/// map (or relaxation) of its superblock. Returns how many it placed.
fn place_missing(
    nodes: &mut HashMap<usize, Node>,
    list: &[usize],
    dims: [usize; 3],
    params: &[Vec<f64>],
    curves: &Curves,
    block: &str,
) -> Result<usize, EngineError> {
    let mut known: Vec<Option<[f64; 3]>> = list.iter().map(|n| nodes.get(n).map(|v| v.p)).collect();
    let listed: Vec<bool> = known.iter().map(Option::is_some).collect();
    let idx0 = |a: usize, b: usize, c: usize| a + dims[0] * (b + dims[1] * c);
    // first: along the lattice lines, between the nearest vertices with a
    // position on both sides, at the fraction of the index space between
    // them (ICEM splits an edge in index space); then lines from those, and so on
    loop {
        let mut found: Vec<(usize, [f64; 3])> = Vec::new();
        for c in 0..dims[2] {
            for b in 0..dims[1] {
                for a in 0..dims[0] {
                    let here = idx0(a, b, c);
                    if known[here].is_some() {
                        continue;
                    }
                    let mut sum = [0.0; 3];
                    let mut n = 0.0;
                    for axis in 0..3 {
                        let at = [a, b, c];
                        let step = |k: usize| {
                            let mut q = at;
                            q[axis] = k;
                            idx0(q[0], q[1], q[2])
                        };
                        let lo = (0..at[axis]).rev().find(|&k| known[step(k)].is_some());
                        let hi = (at[axis] + 1..dims[axis]).find(|&k| known[step(k)].is_some());
                        if let (Some(lo), Some(hi)) = (lo, hi) {
                            let t = &params[axis];
                            let u = (t[at[axis]] - t[lo]) / (t[hi] - t[lo]).max(1e-300);
                            let (p, q) = (
                                known[step(lo)].unwrap_or_default(),
                                known[step(hi)].unwrap_or_default(),
                            );
                            let mut e = [0, 1, 2].map(|k| p[k] + u * (q[k] - p[k]));
                            // on a curve the edges to both neighbours on this line are tied to:
                            // at the fraction of its arc length (no layout offset then)
                            let tie = |k: usize| {
                                let (x, y) = (list[here], list[step(k)]);
                                curves.tied.get(&(x.min(y), x.max(y))).copied()
                            };
                            if let (Some(c1), Some(c2)) = (tie(at[axis] - 1), tie(at[axis] + 1))
                                && c1 == c2
                                && let Some(poly) = curves.polylines.get(&c1)
                                && let Some(x) = icem_curves::along(poly, p, q, u)
                            {
                                for k in 0..3 {
                                    sum[k] += x[k];
                                }
                                n += 1.0;
                                continue;
                            }
                            // the offset from its chord that the nearest
                            // parallel line of three listed vertices has,
                            // turned and scaled onto this chord
                            'template: for other in (0..3).filter(|&o| o != axis) {
                                let mut order: Vec<usize> =
                                    (0..dims[other]).filter(|&m| m != at[other]).collect();
                                order.sort_by_key(|&m| m.abs_diff(at[other]));
                                for m in order {
                                    let shifted = |k: usize| {
                                        let mut x = at;
                                        x[axis] = k;
                                        x[other] = m;
                                        idx0(x[0], x[1], x[2])
                                    };
                                    let (l2, h2, q2) =
                                        (shifted(lo), shifted(hi), shifted(at[axis]));
                                    if !(listed[l2] && listed[h2] && listed[q2]) {
                                        continue;
                                    }
                                    let (p2, r2, x2) = (
                                        known[l2].unwrap_or_default(),
                                        known[h2].unwrap_or_default(),
                                        known[q2].unwrap_or_default(),
                                    );
                                    let dev =
                                        [0, 1, 2].map(|k| x2[k] - (p2[k] + u * (r2[k] - p2[k])));
                                    let side =
                                        [0, 1, 2].map(|k| 0.5 * (p2[k] + r2[k] - p[k] - q[k]));
                                    if let (Some(f2), Some(f1)) = (
                                        frame([0, 1, 2].map(|k| r2[k] - p2[k]), side),
                                        frame([0, 1, 2].map(|k| q[k] - p[k]), side),
                                    ) {
                                        let (len1, len2) = (
                                            icem_curves::distance(p, q),
                                            icem_curves::distance(p2, r2).max(1e-300),
                                        );
                                        let scale = len1 / len2;
                                        let c = f2
                                            .map(|a| a[0] * dev[0] + a[1] * dev[1] + a[2] * dev[2]);
                                        let scaled = [0, 1, 2].map(|k| {
                                            e[k] + scale
                                                * (c[0] * f1[0][k]
                                                    + c[1] * f1[1][k]
                                                    + c[2] * f1[2][k])
                                        });
                                        // close to an end (a thin layer at a wall): the
                                        // template's distance from that end, not scaled
                                        let near_lo = icem_curves::distance(x2, p2)
                                            <= icem_curves::distance(x2, r2);
                                        let (end2, end1) = if near_lo { (p2, p) } else { (r2, q) };
                                        let off = [0, 1, 2].map(|k| x2[k] - end2[k]);
                                        let gap = icem_curves::distance(x2, end2);
                                        if gap < 0.5 * len1.min(len2) {
                                            let c = f2.map(|a| {
                                                a[0] * off[0] + a[1] * off[1] + a[2] * off[2]
                                            });
                                            e = [0, 1, 2].map(|k| {
                                                end1[k]
                                                    + c[0] * f1[0][k]
                                                    + c[1] * f1[1][k]
                                                    + c[2] * f1[2][k]
                                            });
                                        } else {
                                            e = scaled;
                                        }
                                    }
                                    break 'template;
                                }
                            }
                            for k in 0..3 {
                                sum[k] += e[k];
                            }
                            n += 1.0;
                        }
                    }
                    if n > 0.0 {
                        found.push((here, sum.map(|v| v / n)));
                    }
                }
            }
        }
        if found.is_empty() {
            break;
        }
        for (q, p) in found {
            known[q] = Some(p);
        }
    }
    // a vertex on an edge tied to a curve goes onto that curve
    for c in 0..dims[2] {
        for b in 0..dims[1] {
            for a in 0..dims[0] {
                let here = idx0(a, b, c);
                if listed[here] {
                    continue;
                }
                let Some(p) = known[here] else { continue };
                let at = [a, b, c];
                let mut best: Option<([f64; 3], f64)> = None;
                for axis in 0..3 {
                    for k in [at[axis].wrapping_sub(1), at[axis] + 1] {
                        if k >= dims[axis] {
                            continue;
                        }
                        let mut q = at;
                        q[axis] = k;
                        let other = idx0(q[0], q[1], q[2]);
                        let (x, y) = (list[here], list[other]);
                        let Some(poly) = curves
                            .tied
                            .get(&(x.min(y), x.max(y)))
                            .and_then(|id| curves.polylines.get(id))
                        else {
                            continue;
                        };
                        let Some(o) = known[other] else { continue };
                        let reach = icem_curves::distance(p, o);
                        if let Some((foot, d)) = icem_curves::nearest(poly, p)
                            && d < 0.5 * reach
                            && best.is_none_or(|(_, bd)| d < bd)
                        {
                            best = Some((foot, d));
                        }
                    }
                }
                if let Some((foot, _)) = best {
                    known[here] = Some(foot);
                }
            }
        }
    }
    let known = known;
    if listed.iter().all(|&l| l) {
        return Ok(0);
    }
    let have: Vec<[f64; 3]> = known.iter().flatten().copied().collect();
    if have.is_empty() {
        return Err(bad(format!(
            "block {block}: none of its vertices has a position"
        )));
    }
    let mean = [0, 1, 2].map(|c| have.iter().map(|p| p[c]).sum::<f64>() / have.len() as f64);
    let mut pos: Vec<[f64; 3]> = known.iter().map(|k| k.unwrap_or(mean)).collect();
    let idx = |a: usize, b: usize, c: usize| a + dims[0] * (b + dims[1] * c);
    // first guess: the trilinear map of the lattice that fits the listed vertices
    let basis = |a: usize, b: usize, c: usize| -> [f64; 8] {
        let (u, v, w) = (params[0][a], params[1][b], params[2][c]);
        let mut f = [0.0; 8];
        for (m, fm) in f.iter_mut().enumerate() {
            *fm = (if m & 1 == 1 { u } else { 1.0 - u })
                * (if m & 2 == 2 { v } else { 1.0 - v })
                * (if m & 4 == 4 { w } else { 1.0 - w });
        }
        f
    };
    let mut fitted = false;
    if have.len() >= 4 {
        let mut ata = [[0.0f64; 8]; 8];
        let mut atb = [[0.0f64; 3]; 8];
        for c in 0..dims[2] {
            for b in 0..dims[1] {
                for a in 0..dims[0] {
                    if let Some(p) = known[idx(a, b, c)] {
                        let f = basis(a, b, c);
                        for i in 0..8 {
                            for j in 0..8 {
                                ata[i][j] += f[i] * f[j];
                            }
                            for k in 0..3 {
                                atb[i][k] += f[i] * p[k];
                            }
                        }
                    }
                }
            }
        }
        for (i, row) in ata.iter_mut().enumerate() {
            row[i] += 1e-9;
        }
        // Gauss elimination with partial pivoting
        let mut m = ata;
        let mut r = atb;
        let mut ok = true;
        for col in 0..8 {
            let piv = (col..8)
                .max_by(|&x, &y| m[x][col].abs().total_cmp(&m[y][col].abs()))
                .unwrap_or(col);
            if m[piv][col].abs() < 1e-7 {
                ok = false;
                break;
            }
            m.swap(col, piv);
            r.swap(col, piv);
            for row in col + 1..8 {
                let f = m[row][col] / m[col][col];
                let (mc, rc) = (m[col], r[col]);
                for (x, y) in m[row][col..].iter_mut().zip(&mc[col..]) {
                    *x -= f * y;
                }
                for (x, y) in r[row].iter_mut().zip(&rc) {
                    *x -= f * y;
                }
            }
        }
        if ok {
            fitted = true;
            let mut coef = [[0.0f64; 3]; 8];
            for row in (0..8).rev() {
                for k in 0..3 {
                    let mut v = r[row][k];
                    for j in row + 1..8 {
                        v -= m[row][j] * coef[j][k];
                    }
                    coef[row][k] = v / m[row][row];
                }
            }
            for c in 0..dims[2] {
                for b in 0..dims[1] {
                    for a in 0..dims[0] {
                        if known[idx(a, b, c)].is_none() {
                            let f = basis(a, b, c);
                            pos[idx(a, b, c)] =
                                [0, 1, 2].map(|k| (0..8).map(|i| f[i] * coef[i][k]).sum());
                        }
                    }
                }
            }
        }
    }
    // without a fit (too few listed vertices): relax the lattice
    for _ in 0..(if fitted { 0 } else { 400 }) {
        for c in 0..dims[2] {
            for b in 0..dims[1] {
                for a in 0..dims[0] {
                    if known[idx(a, b, c)].is_some() {
                        continue;
                    }
                    let mut sum = [0.0; 3];
                    let mut n = 0.0;
                    let mut add = |q: usize| {
                        for k in 0..3 {
                            sum[k] += pos[q][k];
                        }
                        n += 1.0;
                    };
                    if a > 0 {
                        add(idx(a - 1, b, c));
                    }
                    if a + 1 < dims[0] {
                        add(idx(a + 1, b, c));
                    }
                    if b > 0 {
                        add(idx(a, b - 1, c));
                    }
                    if b + 1 < dims[1] {
                        add(idx(a, b + 1, c));
                    }
                    if c > 0 {
                        add(idx(a, b, c - 1));
                    }
                    if c + 1 < dims[2] {
                        add(idx(a, b, c + 1));
                    }
                    if n > 0.0 {
                        pos[idx(a, b, c)] = sum.map(|v| v / n);
                    }
                }
            }
        }
    }
    let mut count = 0;
    for (q, &l) in listed.iter().enumerate() {
        if !l {
            nodes.insert(
                list[q],
                Node {
                    p: pos[q],
                    kind: 3,
                    entity: PLACED,
                },
            );
            count += 1;
        }
    }
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A made-up blocking in the layout read from the sample files: one
    /// live block of 4 × 3 × 2 cells between x 0..2, y 0..1, z 0..1 and one
    /// dead block beside it; the inlet face at x = 0 on a surface of the
    /// family INLET_A, the face at x = 2 on a wall surface.
    const BLK: &str = "# blocking file written by ICEM CFD - version 14.0\r
\r
SURFACE_PARAMS 2\r
{\r
srf.in 10 1 1.2 1\r
srf.wall 10 1 1.2 1\r
}\r
FAMILIES\r
{\r
INLET_A 1\r
WALLS 1\r
FLUID 1\r
}\r
PREPOINTS 0 internal_ids\r
{\r
}\r
GRID 0 3\r
{\r
0 5\r
2 2\r
3 2\r
}\r
GRID 1 2\r
{\r
0 4\r
1 2\r
}\r
GRID 2 2\r
{\r
0 3\r
1 2\r
}\r
NODES new_numbering\r
{\r
0 0 0 2 0 0 x 0 { 0 0 0 } - 0:0,0\r
2 0 0 2 0 1 x 0 { 1 0 0 } - 1:0,0\r
0 1 0 2 0 2 x 0 { 0 1 0 } - 0:0,1\r
2 1 0 2 0 3 x 0 { 1 1 0 } - 1:0,1\r
0 0 1 2 0 4 x 0 { 0 0 1 } - 0:1,0\r
2 0 1 2 0 5 x 0 { 1 0 1 } - 1:1,0\r
0 1 1 2 0 6 x 0 { 0 1 1 } - 0:1,1\r
2 1 1 2 0 7 x 0 { 1 1 1 } - 1:1,1\r
3 0 0 3 0 8 x 0 { 2 0 0 }\r
3 1 0 3 0 9 x 0 { 2 1 0 }\r
3 0 1 3 0 10 x 0 { 2 0 1 }\r
3 1 1 3 0 11 x 0 { 2 1 1 }\r
}\r
SUPERBLOCKS\r
{\r
{ 0 2 2 2 3 0:0:0 1:0:0 2:0:0 { 0\r
 1 2 3 4 5 6 7 } 0 0 0 }\r
{ 1 2 2 2 -1 0:1:0 1:0:0 2:0:0 { 1\r
 8 3 9 5 10 7 11 } 1 0 0 }\r
}\r
DEFAULT_BUNCHING_LAW default 2\r
EDGE_RATIOS node_nums\r
{\r
1 0 0 2 0.05 1.2 0 0 0.6\r
0 2 0 2 0 2 0 0 10\r
}\r
";

    const TIN: &str = "define_family INLET_A color 1\r
define_family WALLS color 2\r
define_surface height 1 name srf.in family INLET_A tetra_size 10\r
define_surface height 1 name srf.wall family WALLS tetra_size 10\r
define_surface height 1 name srf.wall2 family WALLS tetra_size 10\r
";

    /// Invariant: live blocks with their interval counts, dead blocks
    /// left out, an edge's bunching as a growth law read from its listed
    /// end, and one patch per family with its role, decided from the
    /// surface corners or else by the family of most surfaces. Breaking
    /// change: counts read as cells instead of nodes (5 nodes = 4 cells),
    /// a dead block imported, ends swapped. No other test reads `.blk`.
    #[test]
    fn imports_a_made_up_blocking() {
        let (file, report) = import(BLK, Some(TIN), 0.5).unwrap();
        crate::block::check(&file).unwrap();
        assert_eq!(file.blocks.len(), 1);
        assert_eq!(file.blocks[0].cells, [4, 3, 2]);
        assert_eq!(file.blocks[0].domain, "fluid");
        assert_eq!(report["dead_super_blocks"], 1);
        assert_eq!(report["cells"], 24);
        assert_eq!(file.vertices[1], [1.0, 0.0, 0.0]);
        // edge 1 → 0: the cell 0.05 at node 0, scaled, largest 0.6 scaled
        // an edge with only a largest cell keeps it; the other has a cell.
        // The three edges opposite to each take the same spacing
        assert_eq!(file.edges.len(), 8);
        assert_eq!(report["edges_with_the_spacing_of_an_opposite_edge"], 6);
        for ends in [[3, 2], [5, 4], [7, 6]] {
            let own = file.edges.iter().find(|e| e.vertices == [1, 0]).unwrap();
            let e = file
                .edges
                .iter()
                .find(|e| e.vertices == ends || e.vertices == [ends[1], ends[0]]);
            let law = e.unwrap().distribution.clone();
            let same = law == own.distribution;
            assert!(same, "{ends:?}: {law:?}");
        }
        let e = file.edges.iter().find(|e| e.vertices == [1, 0]).unwrap();
        assert_eq!(
            e.distribution,
            DistributionFile::Growth {
                first: None,
                first_ratio: None,
                last: Some(0.025),
                last_ratio: Some(1.2),
                largest: Some(0.3),
            }
        );
        let names: Vec<(&str, usize)> = file
            .patches
            .iter()
            .map(|p| (p.name.as_str(), p.faces.len()))
            .collect();
        assert_eq!(names, vec![("INLET_A", 1), ("WALLS", 5)]);
        assert_eq!(file.patches[0].role, Some(PatchRole::Inlet));
        assert_eq!(file.patches[1].role, Some(PatchRole::Wall));
        // the four sides have two corners on each surface: a tie, so the
        // family of most surfaces, named in the report
        assert_eq!(report["face_families"]["fallback"], 4);
        assert_eq!(report["face_families"]["from_surfaces"], 2);
    }

    /// Invariant: a face the file lists with a family gets that family,
    /// before any guess from surfaces: here the floor, which would go to the
    /// family of most surfaces, is listed as INLET_A (the first family).
    #[test]
    fn a_listed_face_takes_the_family_of_the_file() {
        let blk = BLK.replace(
            "DEFAULT_BUNCHING_LAW",
            "SUPERFACES\r\n{\r\n{ 2 2 1 \r\n 0 1 2 3 }\r\n}\r\nDEFAULT_BUNCHING_LAW",
        );
        let (file, report) = import(&blk, Some(TIN), 1.0).unwrap();
        assert_eq!(report["face_families"]["from_file"], 1);
        let inlet = file.patches.iter().find(|p| p.name == "INLET_A").unwrap();
        assert!(inlet.faces.iter().any(|f| {
            let mut f = *f;
            f.sort_unstable();
            f == [0, 1, 2, 3]
        }));
    }

    /// Invariant: a file that is not a blocking, and a block that lists
    /// fewer vertices than it spans, are refused with the reason.
    #[test]
    fn refuses_what_it_cannot_read() {
        assert!(import("hello", None, 1.0).is_err());
        let short = BLK.replace(" 1 2 3 4 5 6 7 }", " 1 2 3 4 5 6 }");
        let why = import(&short, None, 1.0).unwrap_err();
        assert!(why.to_string().contains("vertices listed"), "{why}");
    }

    /// The vertices of a lattice of `dims`, listed where `at` gives a point,
    /// placed by `place_missing`; returns the position of each vertex.
    fn placed(dims: [usize; 3], along: &[f64], at: &[Option<[f64; 3]>]) -> Vec<[f64; 3]> {
        let list: Vec<usize> = (0..at.len()).collect();
        let mut nodes: HashMap<usize, Node> = at
            .iter()
            .enumerate()
            .filter_map(|(n, p)| {
                let node = Node {
                    p: (*p)?,
                    kind: 3,
                    entity: 0,
                };
                Some((n, node))
            })
            .collect();
        let params = [along.to_vec(), vec![0.0, 1.0], vec![0.0, 1.0]];
        let curves = Curves {
            tied: &HashMap::new(),
            polylines: &HashMap::new(),
        };
        place_missing(&mut nodes, &list, dims, &params, &curves, "1").unwrap();
        list.iter().map(|n| nodes[n].p).collect()
    }

    fn close(a: [f64; 3], b: [f64; 3]) {
        assert!(icem_curves::distance(a, b) < 1e-12, "{a:?} is not {b:?}");
    }

    /// Invariant: a vertex of a split block takes the bend of the parallel
    /// line that lists it. Breaking change: placing it on the straight chord
    /// (y = 0). The made-up blocking above has no split block.
    #[test]
    fn a_split_vertex_takes_the_layout_of_the_parallel_line() {
        let p = placed(
            [3, 2, 1],
            &[0.0, 0.5, 1.0],
            &[
                Some([0.0, 0.0, 0.0]),
                None,
                Some([2.0, 0.0, 0.0]),
                Some([0.0, 1.0, 0.0]),
                Some([1.0, 1.3, 0.0]),
                Some([2.0, 1.0, 0.0]),
            ],
        );
        close(p[1], [1.0, 0.3, 0.0]);
    }

    /// Invariant: next to a line end (a thin layer at a wall) the vertex
    /// keeps the template's distance from that end. Breaking change: scaling
    /// it with the chord length (x = 0.1). The test above is away from ends.
    #[test]
    fn a_split_vertex_near_an_end_keeps_the_distance_from_it() {
        let p = placed(
            [3, 2, 1],
            &[0.0, 0.05, 1.0],
            &[
                Some([0.0, 0.0, 0.0]),
                None,
                Some([2.0, 0.0, 0.0]),
                Some([0.0, 1.0, 0.0]),
                Some([0.2, 1.0, 0.0]),
                Some([4.0, 1.0, 0.0]),
            ],
        );
        close(p[1], [0.2, 0.0, 0.0]);
    }
}
