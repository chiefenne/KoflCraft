//! Step 1: the feature lines of a surface (FE-01, FE-02).
//!
//! An edge is *strong* when its triangles turn by `strong_deg` or more,
//! on an open border and between two patches. Strong edges alone leave
//! real creases broken where their angle dips (a blend that runs out, a
//! coarse facet), so a strong line that ends in the open is continued
//! along *weak* edges (`weak_deg` or more) that go straight on, and the
//! continuation is taken only when it reaches another line (hysteresis,
//! as in Canny's edge detector, applied along the line). The edges are
//! then cut into lines at the points where three or more meet, where one
//! ends and where a line turns sharply.

use crate::surface::{NONE, Surface, dot, norm, scale, sub};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct DetectOptions {
    /// Turn (degrees) from which an edge is a feature on its own.
    pub strong_deg: f64,
    /// Turn (degrees) from which an edge may continue a strong line.
    pub weak_deg: f64,
    /// A line is cut where its direction turns more than this (degrees).
    pub corner_deg: f64,
    /// A continuation may leave the line's direction by this (degrees).
    pub continue_deg: f64,
}

impl Default for DetectOptions {
    fn default() -> Self {
        Self {
            strong_deg: 40.0,
            weak_deg: 20.0,
            corner_deg: 65.0,
            continue_deg: 45.0,
        }
    }
}

/// What a line's end meets.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum End {
    /// The line is a closed loop without a corner.
    Closed,
    /// A point where `lines` line ends meet (2: a sharp turn).
    Corner { lines: u32 },
    /// The line ends in the open.
    Loose,
}

/// A feature line: a chain of edges between two ends. It ends where
/// three or more lines meet, where it stops, where it turns by more
/// than `corner_deg` and where a fixed line (border) meets a free one.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Line {
    /// The surface's point numbers along the line (FE-08); a closed
    /// loop repeats its first point at the end.
    pub points: Vec<u32>,
    /// The surface's edge numbers along the line.
    pub edges: Vec<u32>,
    pub closed: bool,
    pub length: f64,
    /// Turn of the surface across the line (degrees): smallest, mean
    /// (weighted by length) and largest.
    pub turn_min: f64,
    pub turn_mean: f64,
    pub turn_max: f64,
    /// Share of the length that is a ridge (the rest is a valley).
    pub convex: f64,
    /// Share of the length taken in as a weak continuation.
    pub weak: f64,
    /// The line lies on an open border of the surface.
    pub border: bool,
    /// The line separates two patches.
    pub patch_border: bool,
    pub ends: [End; 2],
    /// The length of the whole run of lines this one is part of: the
    /// lines joined end to end at sharp turns (a small polygon rim is
    /// several lines and one run).
    pub run: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Detection {
    pub options: DetectOptions,
    pub lines: Vec<Line>,
    /// What every edge of the surface is: [`EDGE_NONE`], [`EDGE_STRONG`],
    /// [`EDGE_WEAK`] (a continuation) or [`EDGE_FIXED`] (an open border
    /// or a border between patches, always kept).
    #[serde(skip)]
    pub edge_kind: Vec<u8>,
    /// Strong lines that ended in the open and were joined to another
    /// line along weak edges.
    pub continued: usize,
}

pub const EDGE_NONE: u8 = 0;
pub const EDGE_STRONG: u8 = 1;
pub const EDGE_WEAK: u8 = 2;
pub const EDGE_FIXED: u8 = 3;
const STRONG: u8 = EDGE_STRONG;
const WEAK: u8 = EDGE_WEAK;

/// Finds the feature lines. `patch` gives the patch of every triangle;
/// an edge between two patches is always a feature.
pub fn detect(surface: &Surface, options: &DetectOptions, patch: Option<&[i32]>) -> Detection {
    let strong = options.strong_deg.to_radians();
    let weak = options.weak_deg.to_radians().min(strong);
    let edges = &surface.edges;
    let between_patches = |e: usize| {
        let [f, g] = edges[e].triangles;
        match patch {
            Some(p) if g != NONE => p.get(f as usize) != p.get(g as usize),
            _ => false,
        }
    };
    let mut flag = vec![0u8; edges.len()];
    for (e, edge) in edges.iter().enumerate() {
        if edge.is_border() || between_patches(e) {
            flag[e] = EDGE_FIXED;
        } else if edge.turn >= strong {
            flag[e] = STRONG;
        }
    }
    // edges at every point (compressed rows)
    let n = surface.points.len();
    let mut start = vec![0u32; n + 1];
    for edge in edges {
        start[edge.points[0] as usize + 1] += 1;
        start[edge.points[1] as usize + 1] += 1;
    }
    for i in 0..n {
        start[i + 1] += start[i];
    }
    let mut at = vec![0u32; start[n] as usize];
    let mut fill = start.clone();
    for (e, edge) in edges.iter().enumerate() {
        for p in edge.points {
            at[fill[p as usize] as usize] = e as u32;
            fill[p as usize] += 1;
        }
    }
    let around = |p: u32| &at[start[p as usize] as usize..start[p as usize + 1] as usize];
    let other = |e: u32, p: u32| {
        let [a, b] = edges[e as usize].points;
        if a == p { b } else { a }
    };
    let direction = |from: u32, to: u32| {
        let d = sub(surface.points[to as usize], surface.points[from as usize]);
        let l = norm(d);
        if l > 0.0 { scale(d, 1.0 / l) } else { d }
    };

    // continue the loose ends of strong lines along weak edges
    let mut degree = vec![0u32; n];
    for (e, edge) in edges.iter().enumerate() {
        if flag[e] != 0 {
            degree[edge.points[0] as usize] += 1;
            degree[edge.points[1] as usize] += 1;
        }
    }
    let cos_continue = options.continue_deg.to_radians().cos();
    let mut continued = 0;
    let mut on_path = vec![false; n];
    for p0 in 0..n as u32 {
        if degree[p0 as usize] != 1 {
            continue;
        }
        let Some(&e0) = around(p0).iter().find(|&&e| flag[e as usize] != 0) else {
            continue;
        };
        let mut heading = direction(other(e0, p0), p0);
        let mut here = p0;
        let mut path: Vec<u32> = Vec::new();
        let mut visited = vec![p0];
        on_path[p0 as usize] = true;
        let joined = loop {
            let mut best: Option<(f64, u32)> = None;
            for &e in around(here) {
                if flag[e as usize] != 0 || edges[e as usize].turn < weak {
                    continue;
                }
                let to = other(e, here);
                if on_path[to as usize] {
                    continue;
                }
                let c = dot(heading, direction(here, to));
                if c >= cos_continue && best.is_none_or(|(b, _)| c > b) {
                    best = Some((c, e));
                }
            }
            let Some((_, e)) = best else { break false };
            let to = other(e, here);
            path.push(e);
            if degree[to as usize] > 0 {
                break true;
            }
            heading = direction(here, to);
            here = to;
            on_path[to as usize] = true;
            visited.push(to);
        };
        for p in visited {
            on_path[p as usize] = false;
        }
        if joined {
            continued += 1;
            for e in path {
                flag[e as usize] = WEAK;
                degree[edges[e as usize].points[0] as usize] += 1;
                degree[edges[e as usize].points[1] as usize] += 1;
            }
        }
    }

    let patch_border: Vec<bool> = (0..edges.len()).map(between_patches).collect();
    let alive: Vec<bool> = flag.iter().map(|&k| k != EDGE_NONE).collect();
    let lines = chains(surface, &flag, &alive, &patch_border, options.corner_deg);
    Detection {
        options: *options,
        lines,
        edge_kind: flag,
        continued,
    }
}

/// The line of every edge of the surface, [`NONE`] for none.
pub fn edge_lines(surface: &Surface, lines: &[Line]) -> Vec<u32> {
    let mut edge_line = vec![NONE; surface.edges.len()];
    for (i, line) in lines.iter().enumerate() {
        for &e in &line.edges {
            edge_line[e as usize] = i as u32;
        }
    }
    edge_line
}

/// Chains the edges that are `alive` into lines, in a fixed order.
pub(crate) fn chains(
    surface: &Surface,
    kind: &[u8],
    alive: &[bool],
    patch_border: &[bool],
    corner_deg: f64,
) -> Vec<Line> {
    let edges = &surface.edges;
    let n = surface.points.len();
    let mut start = vec![0u32; n + 1];
    for (e, edge) in edges.iter().enumerate() {
        if alive[e] {
            start[edge.points[0] as usize + 1] += 1;
            start[edge.points[1] as usize + 1] += 1;
        }
    }
    for i in 0..n {
        start[i + 1] += start[i];
    }
    let mut at = vec![0u32; start[n] as usize];
    let mut fill = start.clone();
    for (e, edge) in edges.iter().enumerate() {
        if alive[e] {
            for p in edge.points {
                at[fill[p as usize] as usize] = e as u32;
                fill[p as usize] += 1;
            }
        }
    }
    let around = |p: u32| &at[start[p as usize] as usize..start[p as usize + 1] as usize];
    let degree = |p: u32| start[p as usize + 1] - start[p as usize];
    let other = |e: u32, p: u32| {
        let [a, b] = edges[e as usize].points;
        if a == p { b } else { a }
    };
    let direction = |from: u32, to: u32| {
        let d = sub(surface.points[to as usize], surface.points[from as usize]);
        let l = norm(d);
        if l > 0.0 { scale(d, 1.0 / l) } else { d }
    };
    let fixed = |e: u32| kind[e as usize] == EDGE_FIXED;
    // a line ends where the count of edges is not two, where a fixed
    // line meets a free one and where it turns sharply
    let cos_corner = corner_deg.to_radians().cos();
    let corner = |p: u32| {
        let around = around(p);
        if around.len() != 2 || fixed(around[0]) != fixed(around[1]) {
            return true;
        }
        let (a, b) = (other(around[0], p), other(around[1], p));
        dot(direction(a, p), direction(p, b)) < cos_corner
    };

    let mut used = vec![false; edges.len()];
    let mut raw: Vec<(Vec<u32>, Vec<u32>)> = Vec::new();
    let mut walk = |first: u32, e0: u32, used: &mut Vec<bool>| {
        let mut points = vec![first];
        let mut chain = Vec::new();
        let (mut here, mut e) = (first, e0);
        loop {
            used[e as usize] = true;
            chain.push(e);
            here = other(e, here);
            points.push(here);
            if here == first || corner(here) {
                break;
            }
            match around(here).iter().find(|&&x| !used[x as usize]) {
                Some(&next) => e = next,
                None => break,
            }
        }
        raw.push((points, chain));
    };
    for p in 0..n as u32 {
        if degree(p) == 0 || !corner(p) {
            continue;
        }
        for &e in around(p) {
            if !used[e as usize] {
                walk(p, e, &mut used);
            }
        }
    }
    for p in 0..n as u32 {
        if degree(p) != 2 || corner(p) {
            continue;
        }
        // a loop starts at its lowest point, towards its lower neighbour
        let next = around(p)
            .iter()
            .filter(|&&e| !used[e as usize])
            .min_by_key(|&&e| other(e, p));
        if let Some(&e) = next {
            walk(p, e, &mut used);
        }
    }

    let mut out: Vec<Line> = raw
        .into_iter()
        .map(|(mut points, mut chain)| {
            let closed = points.len() > 1 && points.first() == points.last();
            // one direction for every line: from its lower end
            if !closed && points.last() < points.first() {
                points.reverse();
                chain.reverse();
            }
            let mut line = Line {
                closed,
                length: 0.0,
                turn_min: f64::INFINITY,
                turn_mean: 0.0,
                turn_max: 0.0,
                convex: 0.0,
                weak: 0.0,
                border: false,
                patch_border: false,
                ends: [End::Closed; 2],
                run: 0.0,
                points,
                edges: chain,
            };
            for &e in &line.edges {
                let edge = &edges[e as usize];
                let turn = edge.turn.to_degrees();
                line.length += edge.length;
                line.turn_min = line.turn_min.min(turn);
                line.turn_max = line.turn_max.max(turn);
                line.turn_mean += turn * edge.length;
                if edge.convex {
                    line.convex += edge.length;
                }
                if kind[e as usize] == EDGE_WEAK {
                    line.weak += edge.length;
                }
                line.border |= edge.is_border();
                line.patch_border |= patch_border[e as usize];
            }
            if line.length > 0.0 {
                line.turn_mean /= line.length;
                line.convex /= line.length;
                line.weak /= line.length;
            }
            let end = |p: u32| {
                if closed && !corner(p) {
                    End::Closed
                } else if degree(p) == 1 {
                    End::Loose
                } else {
                    End::Corner { lines: degree(p) }
                }
            };
            if let (Some(&a), Some(&b)) = (line.points.first(), line.points.last()) {
                line.ends = [end(a), end(b)];
            }
            line
        })
        .collect();
    out.sort_by(|a, b| a.points.cmp(&b.points));
    // runs: lines joined end to end where exactly two meet
    let mut first_at = vec![NONE; n];
    let mut parent: Vec<u32> = (0..out.len() as u32).collect();
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            parent[x as usize] = parent[parent[x as usize] as usize];
            x = parent[x as usize];
        }
        x
    }
    for (i, line) in out.iter().enumerate() {
        for p in [line.points[0], line.points[line.points.len() - 1]] {
            if degree(p) != 2 {
                continue;
            }
            if first_at[p as usize] == NONE {
                first_at[p as usize] = i as u32;
            } else {
                let (a, b) = (
                    find(&mut parent, first_at[p as usize]),
                    find(&mut parent, i as u32),
                );
                parent[a.max(b) as usize] = a.min(b);
            }
        }
    }
    let mut run = vec![0.0; out.len()];
    for i in 0..out.len() {
        run[find(&mut parent, i as u32) as usize] += out[i].length;
    }
    for i in 0..out.len() {
        out[i].run = run[find(&mut parent, i as u32) as usize];
    }
    out
}
