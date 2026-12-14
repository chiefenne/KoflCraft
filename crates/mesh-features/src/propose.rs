//! Step 2: keep or relax every line, with the reason (FE-03, FE-04).
//!
//! Open borders, borders between patches and lines kept by hand are
//! fixed. The other candidate edges are chained into lines and one rule
//! at a time relaxes lines; after every rule the remaining edges are
//! chained again, so a crease that noise had cut into pieces is judged
//! as one line. The rules, weakest evidence first (the maintainer's
//! decisions of 2026-12-10):
//!
//! 1. a stub: shorter than `min_cells` local cells with an end in the
//!    open;
//! 2. shallow: the mean turn is below `keep_deg`;
//! 3. a facet of a curved face: a face narrower than `narrow_cells`
//!    local cells on both sides (the faces are merged and measured
//!    again until none is left);
//! 4. beside a narrow face on one side (a chamfer, a thin rim): of the
//!    lines around each narrow face the one the surface turns least
//!    across, one at a time, so the sharper side of a chamfer stays;
//! 5. short: its run (the lines joined end to end at sharp turns) is
//!    shorter than `min_cells` local cells;
//! 6. an open line with an end that meets no other kept line.
//!
//! What is left is kept: sharp, long and connected. The width of a face
//! is 2 A / P, its area over half the length of the lines around it
//! (the width of a long strip).

use crate::detect::{Detection, EDGE_FIXED, EDGE_NONE, End, Line, chains, edge_lines};
use crate::surface::{CellSize, NONE, Point, Surface};
use serde::{Deserialize, Serialize};
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Class {
    Unmarked = 0,
    Keep = 1,
    Relax = 2,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Reason {
    Border = 1,
    PatchBorder = 2,
    Sharp = 3,
    KeptByHand = 4,
    Shallow = 10,
    Stub = 9,
    Short = 11,
    FacetOfCurvedFace = 12,
    NarrowFace = 13,
    EndsInTheOpen = 14,
    RelaxedByHand = 20,
}

impl Reason {
    /// The code stored in the surface file (`edge_reason`).
    pub fn code(self) -> i16 {
        self as i16
    }

    /// The reason in words an engineer reads.
    pub fn text(self) -> &'static str {
        match self {
            Self::Border => "open border of the surface",
            Self::PatchBorder => "border between two patches",
            Self::Sharp => "sharp, long and connected",
            Self::Shallow => "shallow: the surface turns too little here",
            Self::Stub => "short stub that ends in the open",
            Self::Short => "shorter than the cells there",
            Self::FacetOfCurvedFace => "facet of a curved face",
            Self::NarrowFace => "beside a face narrower than one cell",
            Self::EndsInTheOpen => "ends in the open",
            Self::KeptByHand => "kept by hand",
            Self::RelaxedByHand => "relaxed by hand",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Mark {
    pub class: Class,
    pub reason: Reason,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProposeOptions {
    /// Mean turn (degrees) from which a line can be kept.
    pub keep_deg: f64,
    /// Shortest kept line, in local cells.
    pub min_cells: f64,
    /// A face narrower than this many local cells is narrow.
    pub narrow_cells: f64,
    /// Resolve narrow rings (FE-06): a narrow face at least this wide
    /// (the smallest cell allowed there) and at least `ring_cells` local
    /// cells long keeps all its lines and gets cells of its width,
    /// instead of giving up its weakest line. `None`: every narrow face
    /// gives up its weakest line.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolve_rings: Option<f64>,
    /// Shortest ring that is resolved, in local cells along it.
    #[serde(default = "default_ring_cells")]
    pub ring_cells: f64,
}

fn default_ring_cells() -> f64 {
    4.0
}

impl Default for ProposeOptions {
    fn default() -> Self {
        Self {
            keep_deg: 40.0,
            min_cells: 2.0,
            narrow_cells: 1.0,
            resolve_rings: None,
            ring_cells: default_ring_cells(),
        }
    }
}

/// A face between lines that is narrower than the cells there.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NarrowFace {
    pub width: f64,
    pub area: f64,
    /// The local cell size it was compared with.
    pub cell: f64,
    /// A point on the face (the centroid of one of its triangles).
    pub location: Point,
    pub triangles: usize,
    /// Its triangles, so a view can colour exactly the face.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub face: Vec<u32>,
    /// The lines of the proposal that were relaxed for it; for a
    /// resolved ring, its kept lines.
    pub lines: Vec<u32>,
    /// The cell size that resolves it, when it is a ring whose lines all
    /// stay (`ProposeOptions::resolve_rings`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolve: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Proposal {
    pub options: ProposeOptions,
    /// Every candidate edge in exactly one line: the kept lines, chained
    /// through the points the relaxed lines left, and the relaxed lines
    /// as they were when their rule took them.
    pub lines: Vec<Line>,
    /// One mark per line.
    pub marks: Vec<Mark>,
    /// The local cell size at every line (the smallest along it).
    pub cell: Vec<f64>,
    pub narrow_faces: Vec<NarrowFace>,
}

struct Faces {
    of: Vec<u32>,
    area: Vec<f64>,
    perimeter: Vec<f64>,
    count: Vec<usize>,
    sample: Vec<u32>,
}

impl Faces {
    fn triangles_of(&self, f: u32) -> Vec<u32> {
        (0..self.of.len() as u32)
            .filter(|&t| self.of[t as usize] == f)
            .collect()
    }
}

/// The faces of the surface between the edges that still separate.
fn faces(surface: &Surface, alive: &[bool]) -> Faces {
    let n = surface.triangles.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            parent[x as usize] = parent[parent[x as usize] as usize];
            x = parent[x as usize];
        }
        x
    }
    for (e, edge) in surface.edges.iter().enumerate() {
        let [f, g] = edge.triangles;
        if g != NONE && !alive[e] {
            let (a, b) = (find(&mut parent, f), find(&mut parent, g));
            if a != b {
                parent[a.max(b) as usize] = a.min(b);
            }
        }
    }
    let mut of = vec![NONE; n];
    let mut area = Vec::new();
    let mut count = Vec::new();
    let mut sample = Vec::new();
    let mut index = vec![NONE; n];
    for (t, slot) in of.iter_mut().enumerate() {
        let root = find(&mut parent, t as u32) as usize;
        if index[root] == NONE {
            index[root] = area.len() as u32;
            area.push(0.0);
            count.push(0);
            sample.push(t as u32);
        }
        let f = index[root] as usize;
        *slot = f as u32;
        area[f] += surface.areas[t];
        count[f] += 1;
    }
    let mut perimeter = vec![0.0; area.len()];
    for (e, edge) in surface.edges.iter().enumerate() {
        let [f, g] = edge.triangles;
        if g == NONE {
            perimeter[of[f as usize] as usize] += edge.length;
        } else if alive[e] && of[f as usize] != of[g as usize] {
            perimeter[of[f as usize] as usize] += edge.length;
            perimeter[of[g as usize] as usize] += edge.length;
        }
    }
    Faces {
        of,
        area,
        perimeter,
        count,
        sample,
    }
}

impl Faces {
    fn width(&self, f: usize) -> f64 {
        if self.perimeter[f] > 0.0 {
            2.0 * self.area[f] / self.perimeter[f]
        } else {
            f64::INFINITY
        }
    }
}

/// The faces on the two sides of a line (one when it does not separate).
fn sides(surface: &Surface, line: &Line, faces: &Faces) -> Vec<u32> {
    let mut out = Vec::new();
    for &e in &line.edges {
        for t in surface.edges[e as usize].triangles {
            if t != NONE && !out.contains(&faces.of[t as usize]) {
                out.push(faces.of[t as usize]);
            }
        }
    }
    out
}

/// Proposes keep or relax for every line. `size` is the cell size the
/// mesh will have on the surface. `by_hand` gives the class a
/// person set on an edge of the surface ([`hand_marks`]); those edges
/// are never changed.
pub fn propose(
    surface: &Surface,
    detection: &Detection,
    size: CellSize<'_>,
    by_hand: Option<&[Class]>,
    options: &ProposeOptions,
) -> Proposal {
    let n = surface.edges.len();
    let hand = |e: usize| {
        by_hand
            .and_then(|h| h.get(e))
            .copied()
            .unwrap_or(Class::Unmarked)
    };
    // kind: fixed for borders and hand-kept edges; alive: still a line
    let mut kind = detection.edge_kind.clone();
    kind.resize(n, EDGE_NONE);
    let patch_border: Vec<bool> = (0..n)
        .map(|e| kind[e] == EDGE_FIXED && !surface.edges[e].is_border())
        .collect();
    let mut hand_kept = vec![false; n];
    let mut alive = vec![false; n];
    let mut hand_relaxed = vec![false; n];
    for e in 0..n {
        match hand(e) {
            Class::Keep => {
                kind[e] = EDGE_FIXED;
                hand_kept[e] = true;
                alive[e] = true;
            }
            Class::Relax => {
                hand_relaxed[e] = kind[e] != EDGE_FIXED || !surface.edges[e].is_border()
            }
            Class::Unmarked => alive[e] = kind[e] != EDGE_NONE,
        }
        if hand_relaxed[e] {
            alive[e] = false;
        }
    }
    let corner_deg = detection.options.corner_deg;
    let chain = |alive: &[bool]| chains(surface, &kind, alive, &patch_border, corner_deg);
    let cell_of = |l: &Line| {
        l.points
            .iter()
            .map(|&p| size.at(p))
            .fold(f64::INFINITY, f64::min)
    };
    let is_fixed = |l: &Line| {
        l.edges
            .first()
            .is_some_and(|&e| kind[e as usize] == EDGE_FIXED)
    };

    // relaxed lines with their reason and, for the narrow rules, the
    // narrow faces they were relaxed for
    let mut relaxed: Vec<(Line, Reason)> = chain(&hand_relaxed)
        .into_iter()
        .map(|l| (l, Reason::RelaxedByHand))
        .collect();
    let mut narrow: Vec<(NarrowFace, Vec<usize>)> = Vec::new();
    // a narrow face that is resolved: wide enough for the smallest cell
    // and long enough to be a ring or strip, not a sliver
    let is_ring = |fs: &Faces, f: u32, cell: f64| {
        options.resolve_rings.is_some_and(|smallest| {
            let width = fs.width(f as usize);
            width >= smallest
                && width > 0.0
                && fs.area[f as usize] / width >= options.ring_cells * cell
        })
    };
    loop {
        let lines = chain(&alive);
        let free: Vec<usize> = (0..lines.len()).filter(|&i| !is_fixed(&lines[i])).collect();
        let cell: Vec<f64> = lines.iter().map(cell_of).collect();
        let short = |i: usize| lines[i].run < options.min_cells * cell[i];
        let loose = |i: usize| lines[i].ends.contains(&End::Loose);
        let mut hit: Vec<usize> = free
            .iter()
            .copied()
            .filter(|&i| short(i) && loose(i))
            .collect();
        let mut reason = Reason::Stub;
        if hit.is_empty() {
            hit = free
                .iter()
                .copied()
                .filter(|&i| lines[i].turn_mean < options.keep_deg)
                .collect();
            reason = Reason::Shallow;
        }
        if hit.is_empty() {
            let fs = faces(surface, &alive);
            let narrow_sides = |i: usize| -> (usize, Vec<u32>) {
                let s = sides(surface, &lines[i], &fs);
                let limit = options.narrow_cells * cell[i];
                (
                    s.len(),
                    s.into_iter()
                        .filter(|&f| fs.width(f as usize) < limit)
                        .collect(),
                )
            };
            let judged: Vec<(usize, usize, Vec<u32>)> = free
                .iter()
                .map(|&i| {
                    let (count, narrow) = narrow_sides(i);
                    (i, count, narrow)
                })
                .collect();
            let mut chosen: Vec<&(usize, usize, Vec<u32>)> = judged
                .iter()
                .filter(|(_, count, narrow)| *count >= 2 && narrow.len() == *count)
                .collect();
            reason = Reason::FacetOfCurvedFace;
            if chosen.is_empty() {
                // one line per narrow face: the one the surface turns
                // least across, so the sharper side of a chamfer stays
                reason = Reason::NarrowFace;
                // a narrow face with a line kept by hand is decided: the
                // person wants it resolved, so its other line stays too
                let mut decided: Vec<u32> = Vec::new();
                for line in &lines {
                    if line.edges.first().is_some_and(|&e| hand_kept[e as usize]) {
                        decided.extend(sides(surface, line, &fs));
                    }
                }
                let mut weakest: Vec<(u32, usize)> = Vec::new();
                for (k, (i, _, narrow)) in judged.iter().enumerate() {
                    for &f in narrow {
                        if decided.contains(&f) || is_ring(&fs, f, cell[*i]) {
                            continue;
                        }
                        match weakest.iter_mut().find(|(g, _)| *g == f) {
                            Some((_, best)) => {
                                if lines[*i].turn_mean < lines[judged[*best].0].turn_mean {
                                    *best = k;
                                }
                            }
                            None => weakest.push((f, k)),
                        }
                    }
                }
                let mut picked: Vec<usize> = weakest.into_iter().map(|(_, k)| k).collect();
                picked.sort_unstable();
                picked.dedup();
                chosen = picked.into_iter().map(|k| &judged[k]).collect();
            }
            let mut seen: Vec<(u32, usize)> = Vec::new();
            for (i, _, faces_of_line) in chosen {
                hit.push(*i);
                for &f in faces_of_line {
                    // a ring is listed once, with its kept lines, below
                    if is_ring(&fs, f, cell[*i]) {
                        continue;
                    }
                    let at = match seen.iter().find(|(g, _)| *g == f) {
                        Some(&(_, at)) => at,
                        None => {
                            seen.push((f, narrow.len()));
                            narrow.push((
                                NarrowFace {
                                    width: fs.width(f as usize),
                                    area: fs.area[f as usize],
                                    cell: cell[*i],
                                    location: surface.centroid(fs.sample[f as usize] as usize),
                                    triangles: fs.count[f as usize],
                                    face: fs.triangles_of(f),
                                    lines: Vec::new(),
                                    resolve: None,
                                },
                                Vec::new(),
                            ));
                            narrow.len() - 1
                        }
                    };
                    narrow[at].0.cell = narrow[at].0.cell.min(cell[*i]);
                    // the line's place in `relaxed`, once it is pushed below
                    let place = relaxed.len() + hit.len() - 1;
                    narrow[at].1.push(place);
                }
            }
        }
        if hit.is_empty() {
            hit = free.iter().copied().filter(|&i| short(i)).collect();
            reason = Reason::Short;
        }
        if hit.is_empty() {
            hit = free
                .iter()
                .copied()
                .filter(|&i| !lines[i].closed && loose(i))
                .collect();
            reason = Reason::EndsInTheOpen;
        }
        if hit.is_empty() {
            break;
        }
        let mut lines = lines;
        // take the lines out from the back, so the indices stay right
        let mut taken: Vec<(usize, Line)> = Vec::with_capacity(hit.len());
        let mut order: Vec<usize> = (0..hit.len()).collect();
        order.sort_by_key(|&k| std::cmp::Reverse(hit[k]));
        for k in order {
            let line = lines.swap_remove(hit[k]);
            for &e in &line.edges {
                alive[e as usize] = false;
            }
            taken.push((k, line));
        }
        taken.sort_by_key(|(k, _)| *k);
        relaxed.extend(taken.into_iter().map(|(_, l)| (l, reason)));
    }

    // the result: kept lines, then relaxed ones, in a fixed order
    let mut all: Vec<(Line, Mark, usize)> = Vec::new();
    for l in chain(&alive) {
        let reason = if l.border {
            Reason::Border
        } else if l.edges.first().is_some_and(|&e| hand_kept[e as usize]) {
            Reason::KeptByHand
        } else if l.patch_border {
            Reason::PatchBorder
        } else {
            Reason::Sharp
        };
        all.push((
            l,
            Mark {
                class: Class::Keep,
                reason,
            },
            usize::MAX,
        ));
    }
    for (place, (l, reason)) in relaxed.into_iter().enumerate() {
        all.push((
            l,
            Mark {
                class: Class::Relax,
                reason,
            },
            place,
        ));
    }
    all.sort_by(|a, b| a.0.points.cmp(&b.0.points));
    let mut index_of_place = vec![0u32; all.len()];
    for (i, (_, _, place)) in all.iter().enumerate() {
        if *place != usize::MAX {
            index_of_place[*place] = i as u32;
        }
    }
    let mut narrow_faces: Vec<NarrowFace> = narrow
        .into_iter()
        .map(|(mut face, places)| {
            face.lines = places.into_iter().map(|p| index_of_place[p]).collect();
            face
        })
        .collect();
    // the resolved rings: narrow faces between kept lines
    if options.resolve_rings.is_some() {
        // a strip ends at the short lines across its ends, relaxed or not
        let mut bounds = alive.clone();
        for (l, mark, _) in &all {
            if mark.reason == Reason::Short {
                for &e in &l.edges {
                    bounds[e as usize] = true;
                }
            }
        }
        let fs = faces(surface, &bounds);
        let mut rings: Vec<(u32, NarrowFace)> = Vec::new();
        for (i, (l, mark, _)) in all.iter().enumerate() {
            if mark.class != Class::Keep {
                continue;
            }
            let here = cell_of(l);
            for f in sides(surface, l, &fs) {
                if fs.width(f as usize) >= options.narrow_cells * here || !is_ring(&fs, f, here) {
                    continue;
                }
                match rings.iter_mut().find(|(g, _)| *g == f) {
                    Some((_, ring)) => {
                        ring.lines.push(i as u32);
                        ring.cell = ring.cell.min(here);
                    }
                    None => rings.push((
                        f,
                        NarrowFace {
                            width: fs.width(f as usize),
                            area: fs.area[f as usize],
                            cell: here,
                            location: surface.centroid(fs.sample[f as usize] as usize),
                            triangles: fs.count[f as usize],
                            face: fs.triangles_of(f),
                            lines: vec![i as u32],
                            resolve: Some(fs.width(f as usize)),
                        },
                    )),
                }
            }
        }
        // a ring has a line on each side
        narrow_faces.extend(
            rings
                .into_iter()
                .map(|(_, ring)| ring)
                .filter(|ring| ring.lines.len() >= 2),
        );
    }
    let cell = all.iter().map(|(l, _, _)| cell_of(l)).collect();
    let (lines, marks) = all.into_iter().map(|(l, m, _)| (l, m)).unzip();
    Proposal {
        options: *options,
        lines,
        marks,
        cell,
        narrow_faces,
    }
}

/// The class a person set, per edge of the surface, from lines stored by
/// their point numbers (FE-08): the marks survive a new detection with
/// other angles wherever their edges still exist. A pair of points that
/// is not an edge of the surface is skipped.
pub fn hand_marks(surface: &Surface, lines: &[(&[u32], Class)]) -> Vec<Class> {
    let mut out = vec![Class::Unmarked; surface.edges.len()];
    for (points, class) in lines {
        for pair in points.windows(2) {
            if let Some(e) = surface.edge_between(pair[0], pair[1]) {
                out[e] = *class;
            }
        }
    }
    out
}

/// The line of every edge of the surface in a proposal, [`NONE`] for none.
pub fn proposal_edge_lines(surface: &Surface, proposal: &Proposal) -> Vec<u32> {
    edge_lines(surface, &proposal.lines)
}
