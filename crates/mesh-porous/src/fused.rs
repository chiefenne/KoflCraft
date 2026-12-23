//! The structure and its housing as one closed solid (PS-31, PS-32,
//! PS-34, PS-41, PS-42): its triangle surface and a report on the solid
//! and on the passages the fluid takes.
//!
//! The field is sampled on a grid round the housing and its zero set is
//! taken by marching tetrahedra on Kuhn's split, as for the unit cell
//! ([`crate::cell`]); here the solid never reaches the grid's rim, so
//! the surface closes without caps, and the edge vertices of two layers
//! are kept instead of a table of all. Which parts of the solid and of
//! the fluid hang together is found on the same tetrahedra's edges
//! (union-find), so the report speaks of the surface written. Last, the
//! vertices nearest to the same grid node are merged ([`merge`]).

use serde::Serialize;

use crate::body::{Point, cross, dot, length, sub};
use crate::cell::{Grid, Surface};
use crate::file::{Generator, Units};
use crate::housing::{Housed, Kind, Passage, in_parallel};
use crate::tpms::Form;
use crate::unit::{CellError, MAX_NODES};

pub const REPORT_FORMAT: &str = "koflcraft.porous-body";
pub const REPORT_VERSION: &str = "1.0";
/// Grid cubes across a wall that the default resolution aims at.
const CUBES_PER_WALL: f64 = 2.5;
/// Pockets and bits of at most this many grid nodes are not kept.
const CRUMB: usize = 64;
/// The most pockets the report lists one by one.
const LISTED: usize = 20;

/// What to make.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BodyRequest {
    /// Grid cubes along the shortest period; `None` takes as many as the
    /// wall needs and the grid's limit allows.
    pub resolution: Option<usize>,
}

/// One of the passages the fluid takes.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PassageReport {
    /// `a`, `b`, or `both` where the two meet.
    pub passage: &'static str,
    /// How many separate spaces it is made of (each honeycomb channel is
    /// one).
    pub spaces: usize,
    pub volume: f64,
    /// The ports it reaches.
    pub ports: Vec<String>,
}

/// A part that hangs on nothing.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Loose {
    pub at: Point,
    pub volume: f64,
}

/// The report of `porous.body`.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BodyReport {
    pub format: &'static str,
    pub format_version: &'static str,
    pub zone: String,
    pub family: &'static str,
    pub units: &'static str,
    pub housing: String,
    pub housing_kind: &'static str,
    pub grid_step: f64,
    pub grid_cubes: [usize; 3],
    /// Grid cubes across the thinnest wall asked for (0: a network).
    /// Below about 1.5 a wall may have holes.
    pub cubes_per_wall: f64,
    pub triangles: usize,
    pub closed: bool,
    pub open_edges: usize,
    /// The solid written: the housing with the structure.
    pub solid_volume: f64,
    /// The housing's inside, up to its ports.
    pub inside_volume: f64,
    /// What of the inside is left to the fluid, and its share.
    pub fluid_volume: f64,
    pub porosity: f64,
    pub wetted_area: f64,
    /// Wetted area per inside volume.
    pub area_density: f64,
    /// 4 × fluid volume / wetted area.
    pub hydraulic_diameter: f64,
    /// How many separate solids there are; 1 when all is joined.
    pub solid_parts: usize,
    /// Pockets of a few grid cubes that were filled, and bits of solid as
    /// small that were left out.
    pub filled_pockets: usize,
    pub dropped_bits: usize,
    /// Whether everything is as it should be: closed, one solid, every
    /// port fed, the two passages apart, no pocket.
    pub ok: bool,
    /// What is not, in words.
    pub problems: Vec<String>,
    #[serde(rename = "fluid")]
    pub passages: Vec<PassageReport>,
    /// Solid parts that touch neither the housing nor the rest.
    #[serde(rename = "loose", skip_serializing_if = "Vec::is_empty")]
    pub loose: Vec<Loose>,
    /// Fluid that reaches no port: trapped powder or slurry.
    #[serde(rename = "pocket", skip_serializing_if = "Vec::is_empty")]
    pub pockets: Vec<Loose>,
}

/// The fused solid and its report.
#[derive(Clone, Debug, PartialEq)]
pub struct FusedBody {
    pub surface: Surface,
    pub report: BodyReport,
}

/// The thinnest wall of a generator; `None` for a network.
fn wall_of(g: &Generator) -> Option<f64> {
    match g {
        Generator::Tpms(t) => match t.form {
            Form::Sheet { wall } => Some(wall),
            _ => None,
        },
        Generator::Honeycomb(h) => Some(h.wall),
    }
}

/// The grid of a request, without sampling anything.
pub fn plan_body(housed: &Housed, request: &BodyRequest) -> Result<Grid, CellError> {
    let shell = housed.shell;
    let g = &housed.zone.generator;
    let shortest = g
        .period()
        .iter()
        .flatten()
        .fold(f64::INFINITY, |a, &b| a.min(b));
    let (lo, hi) = shell.body.bounds();
    let grid = |h: f64| {
        // Two free cubes round everything solid; the grid does not start
        // on a round number, so flat faces of the housing miss its nodes.
        let pad = shell.housing.wall + 2.37 * h;
        let lo = lo.map(|x| x - pad);
        let cubes = [0, 1, 2].map(|k| ((hi[k] + pad - lo[k]) / h).ceil() as usize);
        Grid {
            lo,
            hi: [0, 1, 2].map(|k| lo[k] + cubes[k] as f64 * h),
            cubes,
        }
    };
    let h = match request.resolution {
        Some(r) if !(4..=512).contains(&r) => {
            return Err(CellError::Request("resolution must be 4 to 512".into()));
        }
        Some(r) => shortest / r as f64,
        None => {
            let mut h = wall_of(g).map_or(shortest / 32.0, |w| {
                (w / CUBES_PER_WALL).min(shortest / 16.0)
            });
            // The count alone, before a grid is made of it.
            let most = |h: f64| {
                (0..3)
                    .map(|k| (hi[k] - lo[k] + 2.0 * shell.housing.wall) / h + 7.0)
                    .product::<f64>()
            };
            while most(h) > MAX_NODES as f64 {
                h *= 1.02;
            }
            h
        }
    };
    let count = (0..3)
        .map(|k| (hi[k] - lo[k] + 2.0 * shell.housing.wall) / h + 6.0)
        .product::<f64>();
    if count > 1.05 * MAX_NODES as f64 {
        return Err(CellError::TooLarge {
            nodes: count as usize,
        });
    }
    Ok(grid(h))
}

/// The seven edges a node owns on Kuhn's split: to the node one step
/// along each non-empty set of axes (bit 0 x, bit 1 y, bit 2 z).
const EDGES: usize = 7;

/// The six tetrahedra of a cube, as corner numbers `x + 2y + 4z`.
const KUHN: [[usize; 4]; 6] = [
    [0, 1, 3, 7],
    [0, 1, 5, 7],
    [0, 2, 3, 7],
    [0, 2, 6, 7],
    [0, 4, 5, 7],
    [0, 4, 6, 7],
];

/// The zero set of `values` where the solid (below zero) stays clear of
/// the grid's rim: a closed surface, normals out of the solid.
fn march(grid: &Grid, values: &[f32]) -> Surface {
    let [nx, ny, nz] = grid.cubes.map(|c| c + 1);
    let layer = nx * ny;
    let h = [0, 1, 2].map(|k| (grid.hi[k] - grid.lo[k]) / grid.cubes[k] as f64);
    let point = |i: [f64; 3]| [0, 1, 2].map(|k| grid.lo[k] + i[k] * h[k]);
    const NONE: u32 = u32::MAX;
    // The vertices on the edges owned by the nodes of layers k and k + 1.
    let mut low = vec![[NONE; EDGES]; layer];
    let mut high = vec![[NONE; EDGES]; layer];
    let mut vertices: Vec<Point> = Vec::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    for k in 0..nz - 1 {
        for j in 0..ny - 1 {
            for i in 0..nx - 1 {
                let base = i + nx * (j + ny * k);
                let node = |c: usize| base + (c & 1) + nx * (c >> 1 & 1) + layer * (c >> 2);
                let v: [f32; 8] = std::array::from_fn(|c| values[node(c)]);
                let solid = v.iter().filter(|x| **x < 0.0).count();
                if solid == 0 || solid == 8 {
                    continue;
                }
                let mut edge = |a: usize, b: usize| {
                    // On Kuhn's split the lower corner's bits lie in the
                    // higher corner's.
                    let (a, b) = (a.min(b), a.max(b));
                    let own = (a & 1) + (a >> 1 & 1) * nx + i + nx * j;
                    let slot = if a >> 2 == 0 {
                        &mut low[own][b - a - 1]
                    } else {
                        &mut high[own][b - a - 1]
                    };
                    if *slot == NONE {
                        *slot = vertices.len() as u32;
                        let (fa, fb) = (f64::from(v[a]), f64::from(v[b]));
                        let t = (fa / (fa - fb)).clamp(0.0, 1.0);
                        let at = |axis: usize, n: usize| {
                            let (ca, cb) = ((a >> axis & 1) as f64, (b >> axis & 1) as f64);
                            n as f64 + ca + t * (cb - ca)
                        };
                        vertices.push(point([at(0, i), at(1, j), at(2, k)]));
                    }
                    *slot
                };
                for tet in KUHN {
                    let mut ins = [0usize; 4];
                    let mut outs = [0usize; 4];
                    let (mut ni, mut no) = (0, 0);
                    for c in tet {
                        if v[c] < 0.0 {
                            ins[ni] = c;
                            ni += 1;
                        } else {
                            outs[no] = c;
                            no += 1;
                        }
                    }
                    if ni == 0 || no == 0 {
                        continue;
                    }
                    let corner = |c: usize| [c & 1, c >> 1 & 1, c >> 2].map(|x| x as f64);
                    let mid = |set: &[usize]| {
                        let mut m = [0.0; 3];
                        for &c in set {
                            for (m, x) in m.iter_mut().zip(corner(c)) {
                                *m += x / set.len() as f64;
                            }
                        }
                        m
                    };
                    let out = sub(mid(&outs[..no]), mid(&ins[..ni]));
                    // Turned by the edges' middles, as in `cell.rs`: a
                    // crossing on a node leaves a triangle without area,
                    // whose own normal says nothing.
                    let mut push = |e: [(usize, usize); 3]| {
                        let m = e.map(|(a, b)| mid(&[a, b]));
                        let t = e.map(|(a, b)| edge(a, b));
                        let n = cross(sub(m[1], m[0]), sub(m[2], m[0]));
                        triangles.push(if dot(n, out) < 0.0 {
                            [t[0], t[2], t[1]]
                        } else {
                            t
                        });
                    };
                    match (ni, no) {
                        (1, _) => push([0, 1, 2].map(|x| (ins[0], outs[x]))),
                        (_, 1) => push([0, 1, 2].map(|x| (outs[0], ins[x]))),
                        _ => {
                            let (a, b, c, d) = (ins[0], ins[1], outs[0], outs[1]);
                            push([(a, c), (a, d), (b, d)]);
                            push([(a, c), (b, d), (b, c)]);
                        }
                    }
                }
            }
        }
        std::mem::swap(&mut low, &mut high);
        high.iter_mut().for_each(|e| *e = [NONE; EDGES]);
    }
    let wall_triangles = triangles.len();
    Surface {
        vertices,
        triangles,
        wall_triangles,
    }
}

/// Merge the vertices nearest to the same grid node into one, where that
/// leaves the surface as it is but for its shape (Treece, Prager and Gee,
/// "Regularised marching tetrahedra: improved iso-surface extraction",
/// Computers & Graphics 23, 1999): about a third of the triangles stay,
/// without the slivers of the plain method.
///
/// The vertices of a group are merged when the triangles round them form
/// a disk: one simple loop round it and Euler number 1. A fan on that
/// loop takes its place, so the surface stays closed and nothing is
/// joined or cut.
fn merge(surface: &mut Surface, lo: Point, step: f64, nodes: [usize; 3]) {
    let node = |p: &Point| {
        let i = [0, 1, 2].map(|k| ((p[k] - lo[k]) / step).round().max(0.0) as u64);
        i[0] + nodes[0] as u64 * (i[1] + nodes[1] as u64 * i[2])
    };
    let mut groups: Vec<(u64, u32)> = surface
        .vertices
        .iter()
        .enumerate()
        .map(|(v, p)| (node(p), v as u32))
        .collect();
    groups.sort_unstable();
    // The triangles round every vertex.
    let mut first = vec![0u32; surface.vertices.len() + 1];
    for v in surface.triangles.iter().flatten() {
        first[*v as usize + 1] += 1;
    }
    for i in 1..first.len() {
        first[i] += first[i - 1];
    }
    let mut round = vec![0u32; 3 * surface.triangles.len()];
    let mut next = first.clone();
    for (t, v) in surface.triangles.iter().enumerate() {
        for v in v {
            round[next[*v as usize] as usize] = t as u32;
            next[*v as usize] += 1;
        }
    }
    drop(next);
    // What each vertex became: itself, or the first of its group.
    let mut now: Vec<u32> = (0..surface.vertices.len() as u32).collect();
    let (mut near, mut rim) = (Vec::new(), Vec::new());
    for group in groups.chunk_by(|a, b| a.0 == b.0) {
        if group.len() < 2 {
            continue;
        }
        let member = |v: u32| group.iter().any(|g| g.1 == v);
        near.clear();
        for g in group {
            let v = g.1 as usize;
            near.extend_from_slice(&round[first[v] as usize..first[v + 1] as usize]);
        }
        near.sort_unstable();
        near.dedup();
        rim.clear();
        let mut faces = 0;
        for &t in &near {
            let t = surface.triangles[t as usize].map(|v| now[v as usize]);
            if t[0] == t[1] || t[1] == t[2] || t[2] == t[0] {
                continue;
            }
            faces += 1;
            for i in 0..3 {
                let (a, b, c) = (t[i], t[(i + 1) % 3], t[(i + 2) % 3]);
                if member(a) && !member(b) && !member(c) {
                    rim.push((b, c));
                }
            }
        }
        // One simple loop of three or more: every vertex starts one edge
        // and following them comes back after all.
        if rim.len() < 3 {
            continue;
        }
        rim.sort_unstable();
        if rim.windows(2).any(|w| w[0].0 == w[1].0) {
            continue;
        }
        let after = |v: u32| rim.binary_search_by_key(&v, |e| e.0).ok().map(|i| rim[i].1);
        let start = rim[0].0;
        let (mut v, mut long) = (after(start), 1);
        while let Some(w) = v
            && w != start
            && long <= rim.len()
        {
            v = after(w);
            long += 1;
        }
        // Euler: V - E + F with 2 E = 3 F + the loop's edges.
        let euler = 2 * (group.len() + rim.len()) as i64 - (faces + rim.len() as i64);
        if v != Some(start) || long != rim.len() || euler != 2 {
            continue;
        }
        let mut middle = [0.0; 3];
        for g in group {
            now[g.1 as usize] = group[0].1;
            let p = surface.vertices[g.1 as usize];
            for k in 0..3 {
                middle[k] += p[k] / group.len() as f64;
            }
        }
        surface.vertices[group[0].1 as usize] = middle;
    }
    surface.triangles.retain_mut(|t| {
        *t = t.map(|v| now[v as usize]);
        t[0] != t[1] && t[1] != t[2] && t[2] != t[0]
    });
    // The vertices left, numbered again.
    let mut number = 0;
    for (v, to) in now.iter_mut().enumerate() {
        if *to == v as u32 {
            surface.vertices[number] = surface.vertices[v];
            *to = number as u32;
            number += 1;
        }
    }
    surface.vertices.truncate(number);
    for v in surface.triangles.iter_mut().flatten() {
        *v = now[*v as usize];
    }
    surface.wall_triangles = surface.triangles.len();
}

/// Which nodes hang together over the edges of Kuhn's split, by class;
/// nodes of class 0 are left out.
struct Parts {
    parent: Vec<u32>,
}

impl Parts {
    fn new(cubes: [usize; 3], class: &[u8]) -> Self {
        let [nx, ny, _] = cubes.map(|c| c + 1);
        let mut p = Self {
            parent: (0..class.len() as u32).collect(),
        };
        for n in 0..class.len() {
            if class[n] == 0 {
                continue;
            }
            let ijk = [n % nx, (n / nx) % ny, n / (nx * ny)];
            for e in 1..8usize {
                if (0..3).any(|a| e >> a & 1 == 1 && ijk[a] >= cubes[a]) {
                    continue;
                }
                let m = n + (e & 1) + nx * (e >> 1 & 1) + nx * ny * (e >> 2);
                if class[m] == class[n] {
                    let (a, b) = (p.root(n as u32), p.root(m as u32));
                    // The lower number stays, so the answer does not hang
                    // on the order.
                    p.parent[a.max(b) as usize] = a.min(b);
                }
            }
        }
        p
    }

    fn root(&mut self, mut n: u32) -> u32 {
        while self.parent[n as usize] != n {
            let up = self.parent[self.parent[n as usize] as usize];
            self.parent[n as usize] = up;
            n = up;
        }
        n
    }
}

#[derive(Clone, Default)]
struct Part {
    first: u32,
    nodes: usize,
    sum: Point,
    ports: u32,
    a: usize,
    b: usize,
}

const SOLID: u8 = 1;
const FLUID: u8 = 2;

/// Make the fused solid of a zone in its housing and look at it.
pub fn fused_body(
    housed: &Housed,
    units: Units,
    request: &BodyRequest,
) -> Result<FusedBody, CellError> {
    let grid = plan_body(housed, request)?;
    let step = (grid.hi[0] - grid.lo[0]) / grid.cubes[0] as f64;
    let [nx, ny, nz] = grid.cubes.map(|c| c + 1);
    let at = |n: usize| {
        let ijk = [n % nx, (n / nx) % ny, n / (nx * ny)];
        [0, 1, 2].map(|k| grid.lo[k] + ijk[k] as f64 * step)
    };
    let rim = |n: usize| {
        let (i, j, k) = (n % nx, (n / nx) % ny, n / (nx * ny));
        i == 0 || j == 0 || k == 0 || i + 1 == nx || j + 1 == ny || k + 1 == nz
    };
    // Per node the field, and whether it is in the solid or the fluid.
    let mut nodes = vec![(0.0f32, 0u8); nx * ny * nz];
    in_parallel(&mut nodes, |n, v| {
        let p = at(n);
        let s = housed.shell.sample(p);
        let f = housed.solid_from(p, &s) as f32;
        let f = if f.is_nan() || rim(n) { f.max(1e-6) } else { f };
        let class = if f < 0.0 {
            SOLID
        } else if housed.flow(p, &s) < 0.0 {
            FLUID
        } else {
            0
        };
        *v = (f, class);
    });
    let mut class: Vec<u8> = nodes.iter().map(|v| v.1).collect();
    let mut values: Vec<f32> = nodes.into_iter().map(|v| v.0).collect();

    let ports = &housed.shell.housing.ports;
    let cell = step * step * step;
    // The parts of the solid and of the fluid, by their first node.
    let look = |class: &[u8], parts: &mut Parts| {
        let mut found: std::collections::BTreeMap<u32, Part> = std::collections::BTreeMap::new();
        for (n, c) in class.iter().enumerate() {
            if *c == 0 {
                continue;
            }
            let r = parts.root(n as u32);
            let p = at(n);
            let part = found.entry(r).or_insert_with(|| Part {
                first: n as u32,
                ..Part::default()
            });
            part.nodes += 1;
            for (sum, x) in part.sum.iter_mut().zip(p) {
                *sum += x;
            }
            if *c == FLUID {
                for (k, q) in ports.iter().enumerate() {
                    let deep = -dot(sub(p, q.at), q.out);
                    let aside = length(cross(sub(p, q.at), q.out));
                    if (0.0..1.8 * step).contains(&deep) && aside < q.radius {
                        part.ports |= 1 << k;
                    }
                }
                // The free space before the structure belongs to no passage.
                let clear = ports.iter().all(|q| {
                    -dot(sub(p, q.at), q.out) > q.clear + q.seal + step
                        || q.passage == Passage::Both
                });
                if clear {
                    if housed.side(p) > 0.0 {
                        part.a += 1;
                    } else {
                        part.b += 1;
                    }
                }
            }
        }
        found
    };
    let mut parts = Parts::new(grid.cubes, &class);
    let mut found = look(&class, &mut parts);
    // Crumbs of a few grid cubes, left where walls meet at a flat angle:
    // a pocket of fluid is filled, a bit of solid left out.
    let most = found
        .values()
        .filter(|p| class[p.first as usize] == SOLID)
        .map(|p| p.nodes)
        .max();
    let crumbs: std::collections::BTreeSet<u32> = found
        .iter()
        .filter(|(_, p)| {
            let small = p.nodes <= CRUMB;
            match class[p.first as usize] {
                SOLID => small && Some(p.nodes) < most,
                _ => small && p.ports == 0 && !ports.is_empty(),
            }
        })
        .map(|(root, _)| *root)
        .collect();
    let (mut filled_pockets, mut dropped_bits) = (0, 0);
    for root in &crumbs {
        match class[found[root].first as usize] {
            SOLID => dropped_bits += 1,
            _ => filled_pockets += 1,
        }
    }
    if !crumbs.is_empty() {
        for n in 0..class.len() {
            if class[n] == 0 || !crumbs.contains(&parts.root(n as u32)) {
                continue;
            }
            (class[n], values[n]) = match class[n] {
                SOLID => (FLUID, 1e-3 * step as f32),
                _ => (SOLID, -1e-3 * step as f32),
            };
        }
        parts = Parts::new(grid.cubes, &class);
        found = look(&class, &mut parts);
    }
    drop(parts);
    let mut surface = march(&grid, &values);
    drop(values);
    merge(&mut surface, grid.lo, step, [nx, ny, nz]);

    let of = |c: u8| -> Vec<Part> {
        let mut l: Vec<Part> = found
            .values()
            .filter(|p| class[p.first as usize] == c)
            .cloned()
            .collect();
        l.sort_by(|a, b| b.nodes.cmp(&a.nodes).then(a.first.cmp(&b.first)));
        l
    };
    let loose = |p: &Part| Loose {
        at: at(p.first as usize),
        volume: p.nodes as f64 * cell,
    };
    let (solids, fluids) = (of(SOLID), of(FLUID));
    let two = two_passages(&housed.zone.generator);
    let mut passages = Vec::new();
    let mut pockets = Vec::new();
    let (mut pocket_count, mut pocket_volume) = (0usize, 0.0);
    let mut problems = Vec::new();
    for f in &fluids {
        if f.ports == 0 && !ports.is_empty() {
            pocket_count += 1;
            pocket_volume += f.nodes as f64 * cell;
            if pockets.len() < LISTED {
                pockets.push(loose(f));
            }
            continue;
        }
        let names: Vec<String> = ports
            .iter()
            .enumerate()
            .filter(|(k, _)| f.ports >> k & 1 == 1)
            .map(|(_, q)| q.name.clone())
            .collect();
        // A few nodes of the other side at the wall's middle do not make
        // a passage.
        let few = (f.a + f.b) / 200;
        let passage = match (two && f.a > few, two && f.b > few) {
            (true, false) => "a",
            (false, true) => "b",
            _ => "both",
        };
        // Honeycomb channels are a space each: those alike count as one.
        let volume = f.nodes as f64 * cell;
        match passages
            .iter_mut()
            .find(|p: &&mut PassageReport| p.passage == passage && p.ports == names)
        {
            Some(p) => {
                p.spaces += 1;
                p.volume += volume;
            }
            None => passages.push(PassageReport {
                passage,
                spaces: 1,
                volume,
                ports: names,
            }),
        }
    }
    let open_edges = surface.open_edges();
    let solid_volume = surface.volume();
    let fluid_volume = fluids.iter().map(|f| f.nodes).sum::<usize>() as f64 * cell;
    let mut structure_nodes = 0usize;
    for (n, c) in class.iter().enumerate() {
        if *c == SOLID {
            let p = at(n);
            let s = housed.shell.baked.sample(p);
            if housed.flow(p, &s) < 0.0 {
                structure_nodes += 1;
            }
        }
    }
    let inside_volume = fluid_volume + structure_nodes as f64 * cell;
    let mut wetted = 0.0;
    for t in &surface.triangles {
        let [a, b, c] = t.map(|v| surface.vertices[v as usize]);
        let n = cross(sub(b, a), sub(c, a));
        let area = 0.5 * length(n);
        if area > 0.0 {
            // A little out of the solid: is it the housing's inside?
            let p =
                [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0 + 0.25 * step * n[k] / (2.0 * area));
            if housed.flow(p, &housed.shell.baked.sample(p)) < 0.0 {
                wetted += area;
            }
        }
    }
    let cubes_per_wall = wall_of(&housed.zone.generator).map_or(0.0, |w| w / step);

    if open_edges > 0 {
        problems.push(format!("the surface has {open_edges} open edges"));
    }
    if cubes_per_wall > 0.0 && cubes_per_wall < 1.5 {
        problems.push(format!(
            "the grid has only {cubes_per_wall:.1} cubes across a wall, so walls may have holes; use a smaller part, larger cells or a thicker wall"
        ));
    }
    if solids.len() > 1 {
        problems.push(format!(
            "{} parts of the solid hang on nothing; the largest near [{}]",
            solids.len() - 1,
            place(at(solids[1].first as usize))
        ));
    }
    if pocket_count > 0 {
        problems.push(format!(
            "{pocket_count} pockets of fluid reach no port ({pocket_volume:.4} {}³ in all); the largest near [{}]",
            units.name(),
            place(pockets[0].at)
        ));
    }
    for (k, q) in ports.iter().enumerate() {
        if !fluids.iter().any(|f| f.ports >> k & 1 == 1) {
            problems.push(format!(
                "port \"{}\" is closed: no fluid reaches it",
                q.name
            ));
        }
    }
    for f in &fluids {
        let feeds = |w: Passage| {
            ports
                .iter()
                .enumerate()
                .find(|(k, q)| f.ports >> k & 1 == 1 && q.passage == w)
                .map(|(_, q)| q.name.as_str())
        };
        if let (Some(a), Some(b)) = (feeds(Passage::A), feeds(Passage::B)) {
            problems.push(format!(
                "the two fluids meet: one space joins port \"{a}\" (passage a) and port \"{b}\" (passage b)"
            ));
        }
    }
    // A honeycomb plugged by turns is a wall-flow filter: its channels
    // end blind on purpose, and the flow goes through the walls.
    let filter = matches!(housed.zone.generator, Generator::Honeycomb(_))
        && ports.iter().any(|q| q.passage != Passage::Both);
    if ports.len() > 1 && !filter {
        for (k, q) in ports.iter().enumerate() {
            let at_port: Vec<&Part> = fluids.iter().filter(|f| f.ports >> k & 1 == 1).collect();
            let blind = at_port.iter().filter(|f| f.ports.count_ones() == 1).count();
            if !at_port.is_empty() && blind == at_port.len() {
                problems.push(format!(
                    "the fluid at port \"{}\" reaches no other port",
                    q.name
                ));
            }
        }
    }
    let share = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
    let report = BodyReport {
        format: REPORT_FORMAT,
        format_version: REPORT_VERSION,
        zone: housed.zone.name.clone(),
        family: housed.zone.generator.family(),
        units: units.name(),
        housing: housed.shell.housing.file.clone(),
        housing_kind: match housed.shell.housing.kind {
            Kind::Solid => "solid",
            Kind::Flow => "flow",
        },
        grid_step: step,
        grid_cubes: grid.cubes,
        cubes_per_wall,
        triangles: surface.triangles.len(),
        closed: open_edges == 0,
        open_edges,
        solid_volume,
        inside_volume,
        fluid_volume,
        porosity: share(fluid_volume, inside_volume),
        wetted_area: wetted,
        area_density: share(wetted, inside_volume),
        hydraulic_diameter: share(4.0 * fluid_volume, wetted),
        solid_parts: solids.len(),
        filled_pockets,
        dropped_bits,
        ok: problems.is_empty(),
        problems,
        passages,
        loose: solids.iter().skip(1).take(LISTED).map(loose).collect(),
        pockets,
    };
    Ok(FusedBody { surface, report })
}

fn place(p: Point) -> String {
    p.map(|x| format!("{x:.3}")).join(", ")
}

/// Whether a structure has two passage systems.
fn two_passages(g: &Generator) -> bool {
    match g {
        Generator::Tpms(t) => matches!(t.form, Form::Sheet { .. }),
        Generator::Honeycomb(_) => true,
    }
}

impl BodyReport {
    /// The report as TOML text.
    pub fn to_toml(&self) -> String {
        toml::to_string(self).unwrap_or_else(|e| format!("# report could not be written: {e}\n"))
    }
}
