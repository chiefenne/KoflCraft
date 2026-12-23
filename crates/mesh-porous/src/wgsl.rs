//! The solid field as WGSL, for MurmelCraft's GPU preview (PS-36, PS-39):
//! the same definitions as the CPU field, so the preview and the exact
//! surface come from one crate.
//!
//! [`shader`] gives the WGSL functions of a zone: `porous_raw(X, Y, Z)`,
//! the TPMS function in the phase angles (generated from the type's
//! formula or yours), and the library [`LIBRARY`] with
//! `porous_solid(p, pz)`, the solid field at a world point, below zero in
//! the walls. Only the type or a typed formula changes the code; every
//! number (cell sizes, wall, level, honeycomb pitch, wall and fillet, the
//! frame) is in the uniform `Porous` that [`params`] packs, so a slider
//! needs no new shader.
//!
//! The GPU takes the gradient of `porous_raw` by central differences in
//! the phase angles (step 1e-3), where the CPU uses dual numbers; both
//! normalise by its length. In `f32` the two agree to about 1e-4 of the
//! cell size, which MurmelCraft's preview test checks.
//!
//! A zone in a housing gets [`HOUSED`] on top ([`housed_shader`]):
//! `porous_solid` then is the joined field of [`Housed`], read from the
//! housing's grid as a texture ([`grid_texels`]) and the uniform
//! `PorousHousing` ([`housing_params`]). The host binds three globals of
//! these names: `porous_grid: texture_3d<f32>`, `porous_sampler: sampler`
//! (linear, clamped to the edge) and `ph: PorousHousing`.

use crate::expr::Formula;
use crate::file::{Generator, Zone};
use crate::honeycomb::CellShape;
use crate::housing::{Across, Baked, Housed, Kind, MAX_KEEP_OUT, MAX_PORTS, Passage, Volume};
use crate::tpms::{Form, TpmsType};

/// The built-in types as formulas in the grammar of [`Formula`]: the same
/// nodal forms as [`crate::tpms::nodal`] (a test checks they agree), from
/// which the WGSL is generated.
pub const BUILT_IN_FORMULAS: [(TpmsType, &str); 9] = [
    (
        TpmsType::Gyroid,
        "sin(X)*cos(Y) + sin(Y)*cos(Z) + sin(Z)*cos(X)",
    ),
    (TpmsType::SchwarzP, "cos(X) + cos(Y) + cos(Z)"),
    (
        TpmsType::SchwarzD,
        "sin(X)*sin(Y)*sin(Z) + sin(X)*cos(Y)*cos(Z) + cos(X)*sin(Y)*cos(Z) + cos(X)*cos(Y)*sin(Z)",
    ),
    (
        TpmsType::Iwp,
        "2*(cos(X)*cos(Y) + cos(Y)*cos(Z) + cos(Z)*cos(X)) - (cos(2*X) + cos(2*Y) + cos(2*Z))",
    ),
    (
        TpmsType::Neovius,
        "3*(cos(X) + cos(Y) + cos(Z)) + 4*cos(X)*cos(Y)*cos(Z)",
    ),
    (
        TpmsType::FischerKochS,
        "cos(2*X)*sin(Y)*cos(Z) + cos(X)*cos(2*Y)*sin(Z) + sin(X)*cos(Y)*cos(2*Z)",
    ),
    (
        TpmsType::Frd,
        "4*cos(X)*cos(Y)*cos(Z) - (cos(2*X)*cos(2*Y) + cos(2*Y)*cos(2*Z) + cos(2*Z)*cos(2*X))",
    ),
    (
        TpmsType::Lidinoid,
        "0.5*(sin(2*X)*cos(Y)*sin(Z) + sin(2*Y)*cos(Z)*sin(X) + sin(2*Z)*cos(X)*sin(Y)) - 0.5*(cos(2*X)*cos(2*Y) + cos(2*Y)*cos(2*Z) + cos(2*Z)*cos(2*X)) + 0.15",
    ),
    (
        TpmsType::SplitP,
        "1.1*(sin(2*X)*sin(Z)*cos(Y) + sin(2*Y)*sin(X)*cos(Z) + sin(2*Z)*sin(Y)*cos(X)) - 0.2*(cos(2*X)*cos(2*Y) + cos(2*Y)*cos(2*Z) + cos(2*Z)*cos(2*X)) - 0.4*(cos(2*X) + cos(2*Y) + cos(2*Z))",
    ),
];

/// The formula of a built-in type.
pub fn built_in_formula(kind: TpmsType) -> Option<&'static str> {
    BUILT_IN_FORMULAS
        .iter()
        .find(|(k, _)| *k == kind)
        .map(|(_, f)| *f)
}

/// Floats in the uniform `Porous` (seven `vec4<f32>`).
pub const PARAMS: usize = 28;

/// The uniform of a zone, in the layout of `struct Porous`:
/// `cell` (xyz cell sizes or the honeycomb's period, w family: 0 TPMS,
/// 1 honeycomb), `form` (TPMS: x form 0 sheet, 1 network, 2 surface,
/// y wall, z level; honeycomb: x shape 0 square or rectangle, 2 hexagon,
/// 3 triangle, y wall, z fillet), `pitch` (honeycomb pitch in xy), then
/// the frame's three axes and its origin.
pub fn params(zone: &Zone) -> [f32; PARAMS] {
    let mut p = [0.0f32; PARAMS];
    match &zone.generator {
        Generator::Tpms(t) => {
            p[0..3].copy_from_slice(&t.cell.map(|c| c as f32));
            p[3] = 0.0;
            let (form, wall, level) = match t.form {
                Form::Sheet { wall } => (0.0, wall, 0.0),
                Form::Network { level } => (1.0, 0.0, level),
                Form::Surface => (2.0, 0.0, 0.0),
            };
            p[4] = form;
            p[5] = wall as f32;
            p[6] = level as f32;
        }
        Generator::Honeycomb(h) => {
            let per = h.period();
            p[0] = per[0] as f32;
            p[1] = per[1] as f32;
            p[3] = 1.0;
            p[4] = match h.shape {
                CellShape::Square | CellShape::Rectangle => 0.0,
                CellShape::Hexagon => 2.0,
                CellShape::Triangle => 3.0,
            };
            p[5] = h.wall as f32;
            p[6] = h.fillet as f32;
            p[8] = h.pitch[0] as f32;
            p[9] = h.pitch[1] as f32;
        }
    }
    for (row, axis) in zone.frame.axes.iter().enumerate() {
        let at = 12 + 4 * row;
        p[at..at + 3].copy_from_slice(&axis.map(|v| v as f32));
    }
    p[24..27].copy_from_slice(&zone.frame.origin.map(|v| v as f32));
    p
}

/// `vec4<f32>` rows of the volumes: the zone's own and what is kept out.
const VOLUMES: usize = MAX_KEEP_OUT + 1;

/// Floats in the uniform `PorousHousing`.
pub const HOUSING_PARAMS: usize = 4 * (4 + 3 * MAX_PORTS + 2 * VOLUMES);

/// What the preview shows of a zone in its housing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Shown {
    /// The structure alone with its fillets, up to the housing's wall.
    #[default]
    Structure,
    /// The housing and the structure as the one solid they become.
    Fused,
}

/// The uniform `PorousHousing` of a zone in its housing. `shift` is
/// subtracted from the file's coordinates, as the host does with the
/// frame's origin.
pub fn housing_params(housed: &Housed, shown: Shown, shift: [f64; 3]) -> [f32; HOUSING_PARAMS] {
    let mut p = [0.0f32; HOUSING_PARAMS];
    let mut put = |row: usize, v: [f64; 4]| {
        p[4 * row..4 * row + 4].copy_from_slice(&v.map(|x| x as f32));
    };
    let at = |q: [f64; 3], w: f64| [q[0] - shift[0], q[1] - shift[1], q[2] - shift[2], w];
    let (zone, h) = (housed.zone, &housed.shell.housing);
    let (grid, j) = (&housed.shell.baked, &zone.join);
    put(0, at(grid.lo, grid.step));
    let n = grid.nodes.map(|n| n as f64);
    let kind = match h.kind {
        Kind::Solid => 0.0,
        Kind::Flow if h.wall > 0.0 => 1.0,
        Kind::Flow => 2.0,
    };
    put(1, [n[0], n[1], n[2], kind]);
    put(2, [j.fillet, j.ramp_band, j.ramp_extra, j.skin]);
    let fused = if shown == Shown::Fused { 1.0 } else { 0.0 };
    put(3, [j.fill_below, h.wall, h.ports.len() as f64, fused]);
    for (i, q) in h.ports.iter().take(MAX_PORTS).enumerate() {
        put(4 + i, at(q.at, q.radius));
        put(4 + MAX_PORTS + i, [q.out[0], q.out[1], q.out[2], q.clear]);
        let passage = match q.passage {
            Passage::Both => 0.0,
            Passage::A => 1.0,
            Passage::B => 2.0,
        };
        let across = if q.across == Across::Port { 1.0 } else { 0.0 };
        put(4 + 2 * MAX_PORTS + i, [passage, across, q.seal, 0.0]);
    }
    let volumes = std::iter::once(zone.fill.as_ref()).chain(zone.keep_out.iter().map(Some));
    let first = 4 + 3 * MAX_PORTS;
    for (i, v) in volumes.take(VOLUMES).enumerate() {
        match v {
            Some(Volume::Box { min, max }) => {
                put(first + i, at(*min, 1.0));
                put(first + VOLUMES + i, at(*max, 0.0));
            }
            Some(Volume::Cylinder { from, to, radius }) => {
                put(first + i, at(*from, 2.0));
                put(first + VOLUMES + i, at(*to, *radius));
            }
            None => {}
        }
    }
    p
}

/// The housing's grid as the texels of an `Rgba16Float` texture, x
/// fastest: `[wall, room, shell, front]` in grid steps.
pub fn grid_texels(grid: &Baked) -> Vec<[u16; 4]> {
    let k = 1.0 / grid.step as f32;
    grid.values.iter().map(|v| v.map(|x| half(k * x))).collect()
}

/// The nearest 16-bit float; beyond its range the largest one.
fn half(x: f32) -> u16 {
    let sign = if x.is_sign_negative() { 0x8000 } else { 0 };
    let a = x.abs().min(65504.0);
    // Below 2^-14 the numbers are evenly spaced by 2^-24.
    if a < 6.103_515_6e-5 {
        return sign | (a * 16_777_216.0).round() as u16;
    }
    let bits = a.to_bits() + 0x1000;
    sign | ((bits >> 13) - (112 << 10)) as u16
}

/// The WGSL of a zone in a housing: [`shader`] with the joined field of
/// [`HOUSED`] in place of the lattice alone.
pub fn housed_shader(zone: &Zone) -> String {
    format!(
        "const PorousPorts: u32 = {MAX_PORTS}u;\nconst PorousVolumes: u32 = {VOLUMES}u;\n{}{HOUSED}",
        lattice(zone)
    )
}

/// The WGSL of a zone alone.
pub fn shader(zone: &Zone) -> String {
    format!("{}{ALONE}", lattice(zone))
}

/// The WGSL of a zone's lattice: `porous_raw` for its type and
/// [`LIBRARY`]. Honeycombs get a `porous_raw` that is never called.
fn lattice(zone: &Zone) -> String {
    let expr = match &zone.generator {
        Generator::Tpms(t) => match (&t.formula, t.kind) {
            (Some(f), TpmsType::Formula) => f.to_wgsl(),
            (_, kind) => built_in_formula(kind)
                .and_then(|text| Formula::parse(text).ok())
                .map(|f| f.to_wgsl())
                .unwrap_or_else(|| "0.0".to_string()),
        },
        Generator::Honeycomb(_) => "0.0".to_string(),
    };
    format!(
        "// Generated by mesh-porous for zone `{}`.\nfn porous_raw(X: f32, Y: f32, Z: f32) -> f32 {{\n    return {expr};\n}}\n\n{LIBRARY}",
        zone.name.replace(['\n', '\r'], " ")
    )
}

/// The fixed part of the WGSL: the uniform, the TPMS forms, the
/// honeycomb's folded rounded polygon and the frame, as in the CPU code
/// (`tpms.rs`, `honeycomb.rs`, `frame.rs`).
pub const LIBRARY: &str = r#"struct Porous {
    cell: vec4<f32>,
    form: vec4<f32>,
    pitch: vec4<f32>,
    ax: vec4<f32>,
    ay: vec4<f32>,
    az: vec4<f32>,
    origin: vec4<f32>,
};

const PorousTau: f32 = 6.283185307179586;
const PorousSqrt3: f32 = 1.7320508075688772;

// The TPMS solid field at a point of the lattice frame, and which side
// of the middle surface it lies on.
fn porous_tpms(q: vec3<f32>, pz: Porous) -> vec2<f32> {
    let k = PorousTau / pz.cell.xyz;
    let ph = q * k;
    let f = porous_raw(ph.x, ph.y, ph.z);
    let h = 1e-3;
    let g = vec3<f32>(
        porous_raw(ph.x + h, ph.y, ph.z) - porous_raw(ph.x - h, ph.y, ph.z),
        porous_raw(ph.x, ph.y + h, ph.z) - porous_raw(ph.x, ph.y - h, ph.z),
        porous_raw(ph.x, ph.y, ph.z + h) - porous_raw(ph.x, ph.y, ph.z - h),
    ) * k / (2.0 * h);
    let longest = max(max(pz.cell.x, pz.cell.y), pz.cell.z);
    let gn = max(length(g), 1e-6 * PorousTau / longest);
    let form = u32(pz.form.x + 0.5);
    let side = f / gn;
    if (form == 0u) {
        return vec2<f32>(abs(side) - 0.5 * pz.form.y, side);
    }
    if (form == 1u) {
        return vec2<f32>((f - pz.form.z) / gn, side);
    }
    return vec2<f32>(side, side);
}

// One edge of the honeycomb's upright cell: xy the outward normal, z the
// distance from the centre.
fn porous_edge(shape: u32, i: u32, pz: Porous) -> vec3<f32> {
    let p = pz.pitch.xy;
    if (shape == 2u) {
        let a = radians(30.0 + 60.0 * f32(i));
        return vec3<f32>(cos(a), sin(a), 0.5 * p.x);
    }
    if (shape == 3u) {
        let r = p.x / (2.0 * PorousSqrt3);
        if (i == 0u) { return vec3<f32>(0.5 * PorousSqrt3, 0.5, r); }
        if (i == 1u) { return vec3<f32>(-0.5 * PorousSqrt3, 0.5, r); }
        return vec3<f32>(0.0, -1.0, r);
    }
    if (i == 0u) { return vec3<f32>(1.0, 0.0, 0.5 * p.x); }
    if (i == 1u) { return vec3<f32>(0.0, 1.0, 0.5 * p.y); }
    if (i == 2u) { return vec3<f32>(-1.0, 0.0, 0.5 * p.x); }
    return vec3<f32>(0.0, -1.0, 0.5 * p.y);
}

fn porous_edges(shape: u32) -> u32 {
    if (shape == 2u) { return 6u; }
    if (shape == 3u) { return 3u; }
    return 4u;
}

fn porous_segment(q: vec2<f32>, a: vec2<f32>, b: vec2<f32>) -> f32 {
    let ab = b - a;
    let l2 = dot(ab, ab);
    var t = 0.0;
    if (l2 > 0.0) {
        t = clamp(dot(q - a, ab) / l2, 0.0, 1.0);
    }
    return length(q - a - t * ab);
}

// The point relative to the centre of its own cell; w: 1 for a triangle
// pointing down.
fn porous_fold(q: vec2<f32>, shape: u32, pz: Porous) -> vec3<f32> {
    let p = pz.pitch.xy;
    if (shape == 2u) {
        let w = vec2<f32>(p.x * PorousSqrt3, p.x);
        let a = q - w * round(q / w);
        let s = q - 0.5 * w;
        let b = s - w * round(s / w);
        if (dot(a, a) <= dot(b, b)) {
            return vec3<f32>(a, 0.0);
        }
        return vec3<f32>(b, 0.0);
    }
    if (shape == 3u) {
        let side = p.x;
        let bb = q.y / (0.5 * PorousSqrt3 * side);
        let aa = q.x / side - 0.5 * bb;
        let ia = floor(aa);
        let ib = floor(bb);
        let up = (aa - ia) + (bb - ib) < 1.0;
        let base = vec2<f32>(ia * side + 0.5 * ib * side, ib * 0.5 * PorousSqrt3 * side);
        var c = base + vec2<f32>(side, side / PorousSqrt3);
        var down = 1.0;
        if (up) {
            c = base + vec2<f32>(0.5 * side, side / (2.0 * PorousSqrt3));
            down = 0.0;
        }
        return vec3<f32>(q - c, down);
    }
    return vec3<f32>(q - p * round(q / p), 0.0);
}

// The honeycomb solid field: minus the distance to the nearest channel.
fn porous_honeycomb(q3: vec3<f32>, pz: Porous) -> f32 {
    let shape = u32(pz.form.x + 0.5);
    let folded = porous_fold(q3.xy, shape, pz);
    let q = folded.xy;
    let flip = select(1.0, -1.0, folded.z > 0.5);
    let shrink = 0.5 * pz.form.y + pz.form.z;
    let n = porous_edges(shape);
    var inside = -1e30;
    for (var i = 0u; i < n; i = i + 1u) {
        let e = porous_edge(shape, i, pz);
        inside = max(inside, dot(flip * e.xy, q) - (e.z - shrink));
    }
    var d = inside;
    if (inside > 0.0) {
        d = 1e30;
        for (var i = 0u; i < n; i = i + 1u) {
            let e0 = porous_edge(shape, i, pz);
            let e1 = porous_edge(shape, (i + 1u) % n, pz);
            let e2 = porous_edge(shape, (i + 2u) % n, pz);
            let a = porous_corner(flip * e0.xy, e0.z - shrink, flip * e1.xy, e1.z - shrink);
            let b = porous_corner(flip * e1.xy, e1.z - shrink, flip * e2.xy, e2.z - shrink);
            d = min(d, porous_segment(q, a, b));
        }
    }
    return -(d - pz.form.z);
}

// Whether the honeycomb's cell round `c` belongs to passage b.
fn porous_cell_b(c: vec2<f32>, down: f32, pz: Porous) -> bool {
    let shape = u32(pz.form.x + 0.5);
    let p = pz.pitch.xy;
    if (shape == 2u) {
        let m = round(2.0 * c.x / (PorousSqrt3 * p.x));
        let n = round(c.y / p.x - 0.5 * m);
        let r = (m - n) - 3.0 * floor((m - n) / 3.0);
        return r < 0.5 || r > 2.5;
    }
    if (shape == 3u) {
        return down > 0.5;
    }
    let s = round(c.x / p.x) + round(c.y / p.y);
    return s - 2.0 * floor(0.5 * s) > 0.5;
}

// Where the lines n·x = da and m·x = db meet.
fn porous_corner(n: vec2<f32>, da: f32, m: vec2<f32>, db: f32) -> vec2<f32> {
    let det = n.x * m.y - n.y * m.x;
    return vec2<f32>(da * m.y - db * n.y, n.x * db - m.x * da) / det;
}

// A world point in the lattice frame.
fn porous_in_frame(p: vec3<f32>, pz: Porous) -> vec3<f32> {
    let d = p - pz.origin.xyz;
    return vec3<f32>(dot(pz.ax.xyz, d), dot(pz.ay.xyz, d), dot(pz.az.xyz, d));
}
"#;

/// `porous_solid` of a zone without a housing.
const ALONE: &str = r#"
// How far one may go without meeting a wall: here nothing is known.
fn porous_free(p: vec3<f32>) -> f32 {
    return 0.0;
}

// The solid field at a world point: below zero in the walls.
fn porous_solid(p: vec3<f32>, pz: Porous) -> f32 {
    let q = porous_in_frame(p, pz);
    if (pz.cell.w > 0.5) {
        return porous_honeycomb(q, pz);
    }
    return porous_tpms(q, pz).x;
}
"#;

/// `porous_solid` of a zone in a housing: [`Housed::solid_baked`], line by
/// line (`housing.rs`).
pub const HOUSED: &str = r#"
struct PorousHousing {
    // xyz the grid's first node, w its spacing
    grid_lo: vec4<f32>,
    // xyz the nodes, w 0 a solid housing, 1 a flow space with a wall
    // round it, 2 one without
    nodes: vec4<f32>,
    // fillet, ramp band, ramp's extra thickness, skin
    join: vec4<f32>,
    // fill_below, the wall round a flow space, ports, 1 to show the
    // housing's metal too
    more: vec4<f32>,
    // xyz a port's middle, w its radius
    port_at: array<vec4<f32>, PorousPorts>,
    // xyz its way out, w the space kept free
    port_out: array<vec4<f32>, PorousPorts>,
    // passage (0 both, 1 a, 2 b), 1 to keep free the port's width only,
    // the seal's thickness
    port_is: array<vec4<f32>, PorousPorts>,
    // the zone's own volume, then those kept out: xyz the low corner or
    // the start, w 0 none, 1 box, 2 cylinder
    volume_a: array<vec4<f32>, PorousVolumes>,
    // xyz the high corner or the end, w the radius
    volume_b: array<vec4<f32>, PorousVolumes>,
};

// The housing at a world point: wall, room, shell, front.
fn porous_housing(p: vec3<f32>) -> vec4<f32> {
    let t = (p - ph.grid_lo.xyz) / ph.grid_lo.w;
    let uvw = (t + 0.5) / ph.nodes.xyz;
    return ph.grid_lo.w * textureSampleLevel(porous_grid, porous_sampler, uvw, 0.0);
}

fn porous_volume(p: vec3<f32>, i: u32) -> f32 {
    let a = ph.volume_a[i];
    let b = ph.volume_b[i];
    if (a.w < 1.5) {
        let q = max(a.xyz - p, p - b.xyz);
        return max(max(q.x, q.y), q.z);
    }
    let d = b.xyz - a.xyz;
    let l = length(d);
    let axis = d / l;
    let r = p - a.xyz;
    let t = dot(r, axis);
    return max(max(-t, t - l), length(cross(r, axis)) - b.w);
}

// Below zero in the space port `i` keeps free, or round it.
fn porous_port_free(p: vec3<f32>, i: u32, narrow: bool) -> f32 {
    let at = ph.port_at[i];
    let out = ph.port_out[i];
    let r = p - at.xyz;
    let free = -(dot(r, out.xyz) + out.w);
    if (narrow) {
        return max(free, length(cross(r, out.xyz)) - at.w * 1.02);
    }
    return free;
}

// Where the structure may be, below zero.
fn porous_room(p: vec3<f32>, s: vec4<f32>) -> f32 {
    var room = max(s.y, s.w);
    for (var i = 0u; i < u32(ph.more.z + 0.5); i = i + 1u) {
        let narrow = ph.port_is[i].y > 0.5 || ph.port_out[i].w == 0.0;
        room = max(room, -porous_port_free(p, i, narrow));
    }
    for (var i = 0u; i < PorousVolumes; i = i + 1u) {
        if (ph.volume_a[i].w > 0.5) {
            let v = porous_volume(p, i);
            room = max(room, select(-v, v, i == 0u));
        }
    }
    return room;
}

fn porous_round_union(a: f32, b: f32, r: f32) -> f32 {
    let u = max(vec2<f32>(r) - vec2<f32>(a, b), vec2<f32>(0.0));
    return max(r, min(a, b)) - length(u);
}

// How far one may go from `p` without meeting a wall; zero near them.
fn porous_free(p: vec3<f32>) -> f32 {
    let s = porous_housing(p);
    var free = porous_room(p, s);
    if (ph.more.w > 0.5) {
        free = min(free, porous_metal(s));
    }
    return max(free, 0.0);
}

fn porous_metal(s: vec4<f32>) -> f32 {
    if (ph.nodes.w < 0.5) {
        return s.x;
    }
    if (ph.nodes.w < 1.5) {
        return max(max(s.z - ph.more.y, s.x), s.w);
    }
    return 1e30;
}

// The solid field at a world point: below zero in the solid shown.
fn porous_solid(p: vec3<f32>, pz: Porous) -> f32 {
    let s = porous_housing(p);
    var metal = 1e30;
    if (ph.more.w > 0.5) {
        metal = porous_metal(s);
    }
    let room = porous_room(p, s);
    if (room >= 0.0) {
        return min(metal, max(room, 1e-30));
    }
    let wall = s.x - ph.join.w;
    let q = porous_in_frame(p, pz);
    var walls = 0.0;
    var side = 0.0;
    if (pz.cell.w > 0.5) {
        walls = porous_honeycomb(q, pz);
        let folded = porous_fold(q.xy, u32(pz.form.x + 0.5), pz);
        let c = q.xy - folded.xy;
        let apothem = porous_edge(u32(pz.form.x + 0.5), 0u, pz).z;
        let low = min(apothem, porous_edge(u32(pz.form.x + 0.5), 1u, pz).z) - 0.5 * pz.form.y;
        if (ph.more.x > 0.0) {
            let at = pz.origin.xyz + pz.ax.xyz * c.x + pz.ay.xyz * c.y + pz.az.xyz * q.z;
            let open = porous_housing(at).x - ph.join.w;
            if (open < (2.0 * ph.more.x - 1.0) * low) {
                walls = min(walls, -0.5 * pz.form.y);
            }
        }
        side = select(pz.form.y, -low, porous_cell_b(c, folded.z, pz));
    } else {
        let t = porous_tpms(q, pz);
        walls = t.x;
        side = t.y;
    }
    if (ph.join.y > 0.0) {
        let t = clamp(wall / ph.join.y, 0.0, 1.0);
        walls = walls - 0.5 * ph.join.z * (1.0 - t * t * (3.0 - 2.0 * t));
    }
    var solid = min(wall, walls);
    if (ph.join.x > 0.0) {
        solid = porous_round_union(wall, walls, ph.join.x);
    }
    for (var i = 0u; i < u32(ph.more.z + 0.5); i = i + 1u) {
        let is = ph.port_is[i];
        if (is.x > 0.5) {
            let free = porous_port_free(p, i, is.y > 0.5);
            let layer = abs(free - 0.5 * is.z) - 0.5 * is.z;
            solid = min(solid, max(layer, select(side, -side, is.x > 1.5)));
        }
    }
    solid = max(solid, room);
    if (ph.more.w < 0.5) {
        // The structure alone ends at the housing's wall.
        return max(solid, -s.x);
    }
    return min(metal, solid);
}
"#;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dual::Dual;
    use crate::tpms::nodal;

    /// Invariant: the formula each built-in type's WGSL is generated from
    /// is the same function as the CPU's nodal form. A coefficient changed
    /// in one place only (0.15 of the Lidinoid, 1.1 of the Split P) makes
    /// the preview show another surface than the exact one; only this test
    /// compares the two sources.
    #[test]
    fn the_preview_formulas_are_the_nodal_forms() {
        for kind in TpmsType::BUILT_IN {
            let text = built_in_formula(kind).expect("every built-in type has a formula");
            let f = Formula::parse(text).expect("parses");
            for i in 0..200 {
                let t = i as f64;
                let p = [0.37, 0.71, 1.13].map(|k| (t * k) % std::f64::consts::TAU);
                let x = [Dual::var(p[0], 0), Dual::var(p[1], 1), Dual::var(p[2], 2)];
                let (a, b) = (f.eval(x), nodal(kind, x));
                assert!((a.v - b.v).abs() < 1e-12, "{kind:?} at {p:?}");
                for k in 0..3 {
                    assert!(
                        (a.d[k] - b.d[k]).abs() < 1e-12,
                        "{kind:?} gradient at {p:?}"
                    );
                }
            }
        }
    }

    /// Invariant: the WGSL of a formula keeps its meaning: brackets around
    /// every operation, whole powers as products (a negative base stays
    /// defined), other powers as `pow`, numbers as float literals. A
    /// missing bracket would let WGSL's precedence change `-X^2`; an
    /// integer literal (`2`) would not type-check against `f32` in a
    /// product with a call.
    #[test]
    fn formulas_become_bracketed_wgsl() {
        let w = |s: &str| Formula::parse(s).expect("parses").to_wgsl();
        assert_eq!(w("-X^2"), "(-(X * X))");
        assert_eq!(w("2*sin(X)"), "(2.0 * sin(X))");
        assert_eq!(w("Y^-2"), "(1.0 / (Y * Y))");
        assert_eq!(w("abs(Z)^0.5"), "pow(abs(Z), 0.5)");
        assert_eq!(
            w("max(X, 1e-3) - pi"),
            "(max(X, 0.001) - 3.141592653589793)"
        );
    }

    /// Invariant: the uniform carries every number of the zone in the
    /// place the WGSL reads it, and the shader holds the zone's formula.
    /// Swapping wall and level, or the frame's rows, would move the
    /// preview's walls without any WGSL change; MurmelCraft's GPU test
    /// checks the values, this one the layout the struct documents.
    #[test]
    fn the_uniform_and_shader_follow_the_zone() {
        let text = crate::file::starter("honeycomb").expect("honeycomb");
        let s = crate::file::read(text).expect("reads");
        let p = params(&s.zones[0]);
        assert_eq!(p[3], 1.0);
        assert!((p[8] - 1.27).abs() < 1e-6 && (p[5] - 0.1016).abs() < 1e-6);
        assert_eq!(&p[12..15], &[1.0, 0.0, 0.0]);
        let tpms = crate::file::read(crate::file::starter("tpms").expect("tpms")).expect("reads");
        let p = params(&tpms.zones[0]);
        assert_eq!((p[0], p[3], p[4], p[5]), (5.0, 0.0, 0.0, 0.4));
        let code = shader(&tpms.zones[0]);
        assert!(code.contains("fn porous_raw(X: f32, Y: f32, Z: f32) -> f32"));
        assert!(code.contains("((sin(X) * cos(Y))"), "{code}");
        assert!(code.contains("fn porous_solid(p: vec3<f32>, pz: Porous) -> f32"));
    }

    /// Invariant: 16-bit floats round to the nearest and never overflow:
    /// an infinite `front` would poison every texel read beside it.
    #[test]
    fn halves_are_the_nearest_16_bit_floats() {
        for (x, h) in [
            (0.0, 0x0000),
            (1.0, 0x3c00),
            (-2.0, 0xc000),
            (0.333_333_34, 0x3555),
            (1.0 + 0.75 / 1024.0, 0x3c01),
            (2.0 - 0.25 / 1024.0, 0x4000),
            (5.960_464_5e-8, 0x0001),
            (65504.0, 0x7bff),
            (-1.0e9, 0xfbff),
        ] {
            assert_eq!(half(x), h, "{x}");
        }
    }

    /// Invariant: the generated WGSL parses and validates for every
    /// built-in type, a typed formula and a honeycomb, alone and in a
    /// housing, so MurmelCraft never
    /// gets a shader the GPU refuses. A WGSL slip in the library (a missing
    /// `;`, an `i32` where an `f32` is wanted) breaks every preview, and
    /// the crate's other tests never compile WGSL.
    #[test]
    fn the_generated_wgsl_validates() {
        let tpms = crate::file::starter("tpms").expect("tpms");
        let mut texts: Vec<String> = TpmsType::BUILT_IN
            .iter()
            .map(|k| tpms.replace("\"gyroid\"", &format!("\"{}\"", k.name())))
            .collect();
        texts.push(tpms.replace(
            "type = \"gyroid\"",
            "type = \"formula\"\nformula = \"-sin(X)^2 + abs(cos(Y))^0.5*max(cos(Z), 0.1) - 0.2\"",
        ));
        texts.push(
            crate::file::starter("honeycomb")
                .expect("honeycomb")
                .to_string(),
        );
        const HOST: &str = "@group(0) @binding(1) var porous_grid: texture_3d<f32>;\n@group(0) @binding(2) var porous_sampler: sampler;\n@group(0) @binding(3) var<uniform> ph: PorousHousing;\n";
        let zones: Vec<Zone> = texts
            .iter()
            .flat_map(|t| {
                crate::file::read(t)
                    .unwrap_or_else(|e| panic!("{e:?}"))
                    .zones
            })
            .collect();
        let codes = zones
            .iter()
            .flat_map(|z| [shader(z), format!("{}{HOST}", housed_shader(z))]);
        for code in codes {
            let code = format!(
                "{}\n@group(0) @binding(0) var<uniform> pz: Porous;\n@fragment fn main(@builtin(position) p: vec4<f32>) -> @location(0) vec4<f32> {{ return vec4<f32>(porous_solid(p.xyz, pz) + porous_free(p.xyz)); }}\n",
                code
            );
            let module = naga::front::wgsl::parse_str(&code)
                .unwrap_or_else(|e| panic!("{}\n{code}", e.emit_to_string(&code)));
            naga::valid::Validator::new(
                naga::valid::ValidationFlags::all(),
                naga::valid::Capabilities::empty(),
            )
            .validate(&module)
            .unwrap_or_else(|e| panic!("{e:?}\n{code}"));
        }
    }
}
