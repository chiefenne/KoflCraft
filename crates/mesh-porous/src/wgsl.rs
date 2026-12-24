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
//!
//! A graded zone ([`crate::lattice`]) also reads the uniform
//! `pg: PorousGrade` ([`grade_params`]) and, where its phases were solved,
//! the texture `porous_phases: texture_3d<f32>` (the values of
//! [`phase_grid`] as `Rgba32Float`, read node by node, so it need not be
//! filterable). The code names them only when it needs them. Which curves
//! and formulas there are is code; every number of theirs is not.

use crate::expr::Formula;
use crate::file::Generator;
use crate::grade::{Combine, Curves, From, MAX_DISTANCES, MAX_POINTS, Shape, profile_of};
use crate::honeycomb::CellShape;
use crate::housing::{Across, Baked, Housed, Kind, MAX_KEEP_OUT, MAX_PORTS, Passage, Volume};
use crate::lattice::Lattice;
use crate::phase::{How, PhaseGrid, TABLE};
use crate::tpms::{Form, Tpms, TpmsType};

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
/// 3 triangle, y wall, z fillet), `pitch` (honeycomb pitch in xy, z the
/// shortest cell of [`Lattice::finest`]), then the frame's three axes and its origin.
pub fn params(lattice: &Lattice) -> [f32; PARAMS] {
    let zone = &lattice.zone;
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
    p[10] = lattice.finest().0 as f32;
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

/// Rows of `PorousGrade` before the profiles.
const HEAD: usize = 4;
/// Rows of a profile: two and its points, two to a row.
const PROFILE: usize = 2 + MAX_POINTS / 2;
/// Profiles: x, y, z and r of the thickness, then of the blend's weight.
const PROFILES: usize = 8;
const DISTANCES: usize = HEAD + PROFILES * PROFILE;
const TABLES: usize = DISTANCES + 2 * MAX_DISTANCES;
/// Rows of a phase table: one and its nodes, two to a row.
const TABLE_ROWS: usize = 1 + TABLE.div_ceil(2);
const GRADE_ROWS: usize = TABLES + 3 * TABLE_ROWS;

/// Floats in the uniform `PorousGrade`.
pub const GRADE_PARAMS: usize = 4 * GRADE_ROWS;

/// The uniform `PorousGrade` of a graded zone, in rows of four: the wave
/// numbers and the cells round the axis; the phase grid's first node,
/// spacing and nodes with the step of the blend's weight; the steepness
/// of the two types and the second one's level; then the profiles, the
/// distances and the phase tables. `None` for a plain zone, whose code
/// does not read it.
pub fn grade_params(lattice: &Lattice) -> Option<Vec<f32>> {
    let zone = &lattice.zone;
    if zone.is_plain() {
        return None;
    }
    let mut rows = vec![[0.0f64; 4]; GRADE_ROWS];
    let w = lattice.phases.wave;
    rows[0] = [w[0], w[1], w[2], f64::from(zone.around.unwrap_or(0))];
    if let How::Solved(g) = &lattice.phases.how {
        let n = g.nodes.map(|n| n as f64);
        rows[1] = [g.lo[0], g.lo[1], g.lo[2], g.step];
        rows[2] = [n[0], n[1], n[2], 0.0];
    }
    rows[2][3] = lattice.step;
    let blend = zone.grade.as_ref().and_then(|g| g.blend.as_ref());
    let level = blend.map_or(0.0, |b| level(&b.tpms));
    rows[3] = [lattice.steep[0], lattice.steep[1], level, 0.0];
    if let Some(g) = &zone.grade {
        let sets = [g.thickness.as_ref(), blend.map(|b| &b.weight)];
        for (i, c) in sets.iter().enumerate() {
            let Some(c) = c else { continue };
            for (k, p) in c.profiles.iter().enumerate() {
                let Some(p) = p else { continue };
                let at = HEAD + PROFILE * (4 * i + k);
                let shape = match p.shape {
                    Shape::Linear => 0.0,
                    Shape::Power => 1.0,
                    Shape::Smooth => 2.0,
                    Shape::Table => 3.0,
                };
                rows[at] = [shape, p.over[0], p.over[1], p.from];
                rows[at + 1] = [p.to, p.exponent, p.points.len() as f64, 0.0];
                for (j, q) in p.points.iter().enumerate().take(MAX_POINTS) {
                    rows[at + 2 + j / 2][2 * (j % 2)..][..2].copy_from_slice(q);
                }
            }
        }
        for (i, d) in g.distances.iter().enumerate().take(MAX_DISTANCES) {
            let (kind, radius) = match d.from {
                From::Point => (0.0, 0.0),
                From::Line => (1.0, 0.0),
                From::Plane => (2.0, 0.0),
                From::Disc(r) => (3.0, r),
            };
            rows[DISTANCES + 2 * i] = [d.at[0], d.at[1], d.at[2], kind];
            rows[DISTANCES + 2 * i + 1] = [d.dir[0], d.dir[1], d.dir[2], radius];
        }
    }
    if let How::Tables(t) = &lattice.phases.how {
        for (a, t) in t.iter().enumerate() {
            let Some(t) = t else { continue };
            let at = TABLES + a * TABLE_ROWS;
            rows[at] = [t.lo, t.step, 0.0, 0.0];
            for (j, n) in t.nodes.iter().enumerate() {
                rows[at + 1 + j / 2][2 * (j % 2)..][..2].copy_from_slice(n);
            }
        }
    }
    Some(rows.iter().flatten().map(|x| *x as f32).collect())
}

/// The grid of a zone's solved phases, for the texture `porous_phases`.
pub fn phase_grid(lattice: &Lattice) -> Option<&PhaseGrid> {
    match &lattice.phases.how {
        How::Solved(g) => Some(g),
        _ => None,
    }
}

fn level(t: &Tpms) -> f64 {
    match t.form {
        Form::Network { level } => level,
        _ => 0.0,
    }
}

/// The WGSL of a zone in a housing: [`shader`] with the joined field of
/// [`HOUSED`] in place of the lattice alone.
pub fn housed_shader(lattice: &Lattice) -> String {
    format!(
        "const PorousPorts: u32 = {MAX_PORTS}u;\nconst PorousVolumes: u32 = {VOLUMES}u;\n{}{HOUSED}",
        code(lattice)
    )
}

/// The WGSL of a zone alone.
pub fn shader(lattice: &Lattice) -> String {
    format!("{}{ALONE}", code(lattice))
}

/// A type's function in the phase angles as WGSL.
fn formula(t: &Tpms) -> String {
    match (&t.formula, t.kind) {
        (Some(f), TpmsType::Formula) => f.to_wgsl(),
        (_, kind) => built_in_formula(kind)
            .and_then(|text| Formula::parse(text).ok())
            .map_or_else(|| "0.0".to_string(), |f| f.to_wgsl()),
    }
}

/// A type's function and its value less its level with its gradient in
/// the lattice frame, under names ending in `name`.
fn type_code(t: &Tpms, name: &str) -> String {
    let raw = format!("porous_raw{name}");
    format!(
        "fn {raw}(X: f32, Y: f32, Z: f32) -> f32 {{\n    return {};\n}}\n\n{}",
        formula(t),
        TYPE.replace("porous_raw", &raw)
            .replace("porous_type", &format!("porous_type{name}"))
    )
}

/// The WGSL of a zone's lattice: what its type, its phases and its
/// grading make different, and [`LIBRARY`]. Honeycombs get a type that is
/// never called.
fn code(lattice: &Lattice) -> String {
    let zone = &lattice.zone;
    let grade = zone.grade.as_ref();
    let mut out = format!(
        "// Generated by mesh-porous for zone `{}`.\n",
        zone.name.replace(['\n', '\r'], " ")
    );
    let blend = grade.and_then(|g| g.blend.as_ref());
    match &zone.generator {
        Generator::Tpms(t) => {
            out += &type_code(t, "");
            if let Some(b) = blend {
                out += &type_code(&b.tpms, "_b");
            }
        }
        Generator::Honeycomb(_) => {
            out += "fn porous_raw(X: f32, Y: f32, Z: f32) -> f32 {\n    return 0.0;\n}\n\n";
            out += TYPE;
        }
    }
    out += LIBRARY;
    if zone.is_plain() {
        return out + PLAIN;
    }
    out += &format!(
        "const PorousGradeRows: u32 = {GRADE_ROWS}u;\nconst PorousProfileRows: u32 = {PROFILE}u;\nconst PorousDistances: u32 = {DISTANCES}u;\nconst PorousTables: u32 = {TABLES}u;\nconst PorousTableRows: u32 = {TABLE_ROWS}u;\nconst PorousTable: u32 = {TABLE}u;\n{GRADED}"
    );
    // The phases.
    let round = zone.around.is_some();
    out += "\nfn porous_phase(q: vec3<f32>, pz: Porous) -> PorousPhase {\n";
    out += if round {
        "    var ph = porous_round(q);\n"
    } else {
        "    var ph = porous_even(q, pg.rows[0].xyz);\n"
    };
    match &lattice.phases.how {
        How::Even => {}
        How::Tables(t) => {
            for (a, t) in t.iter().enumerate() {
                if t.is_none() {
                    continue;
                }
                let (axis, along) = (["x", "y", "z"][a], place(profile_of(a, round)));
                out += &format!(
                    "    let t{axis} = porous_table({a}u, {along});\n    ph.at.{axis} = t{axis}.x;\n    ph.g{axis} = ph.g{axis} * (t{axis}.y / pg.rows[0].{axis});\n"
                );
            }
        }
        How::Solved(_) => out += "    ph = porous_solved(q, ph);\n",
    }
    out += "    return ph;\n}\n";
    if matches!(lattice.phases.how, How::Solved(_)) {
        out += SOLVED;
    }
    // The wall and the blend.
    let own = if lattice.wall().is_some() {
        "pz.form.y"
    } else {
        "0.0"
    };
    out += "\nfn porous_grown(q: vec3<f32>, pz: Porous) -> f32 {\n";
    match grade.and_then(|g| g.thickness.as_ref()) {
        Some(c) => out += &format!("{}    return v - {own};\n}}\n", curves(c, own, 0)),
        None => out += "    return 0.0;\n}\n",
    }
    if let Some(b) = blend {
        let start = match b.weight.combine {
            Combine::Product => "1.0",
            Combine::Sum => "0.0",
        };
        out += &format!(
            "\nfn porous_weight(q: vec3<f32>, pz: Porous) -> f32 {{\n{}    return clamp(v, 0.0, 1.0);\n}}\n{BLENDED}",
            curves(&b.weight, start, 4)
        );
    } else {
        out += UNBLENDED;
    }
    if grade.is_some_and(|g| g.needs_housing()) {
        out += WALL;
    }
    out
}

/// The place along axis `i` of x, y, z and r.
fn place(i: Option<usize>) -> &'static str {
    ["q.x", "q.y", "q.z", "length(q.xy)"][i.unwrap_or(1).min(3)]
}

/// Lines that make `v` from `start` with the curves; `first` is the number
/// of their first profile.
fn curves(c: &Curves, start: &str, first: usize) -> String {
    let sign = match c.combine {
        Combine::Product => "*",
        Combine::Sum => "+",
    };
    let mut out = format!("    var v = {start};\n");
    for (i, p) in c.profiles.iter().enumerate() {
        if p.is_some() {
            let n = first + i;
            out += &format!(
                "    v = v {sign} porous_profile({n}u, {});\n",
                place(Some(i))
            );
        }
    }
    if let Some(f) = &c.formulas[0] {
        let names: Vec<String> = (0..4)
            .map(|i| place(Some(i)).to_string())
            .chain(std::iter::once("porous_wall(q, pz)".to_string()))
            .chain((0..MAX_DISTANCES).map(|i| format!("porous_distance({i}u, q)")))
            .collect();
        out += &format!("    v = v {sign} {};\n", f.to_wgsl_with(&names));
    }
    out
}

/// A TPMS type at the phases of a point: its value less its level (x) and
/// its gradient in the lattice frame.
const TYPE: &str = r#"fn porous_type(ph: PorousPhase) -> vec4<f32> {
    let h = 1e-3;
    // The types repeat: near zero the differences keep their digits, also
    // hundreds of cells away.
    let a = ph.at - PorousTau * round(ph.at / PorousTau);
    let d = vec3<f32>(
        porous_raw(a.x + h, a.y, a.z) - porous_raw(a.x - h, a.y, a.z),
        porous_raw(a.x, a.y + h, a.z) - porous_raw(a.x, a.y - h, a.z),
        porous_raw(a.x, a.y, a.z + h) - porous_raw(a.x, a.y, a.z - h),
    ) / (2.0 * h);
    return vec4<f32>(porous_raw(a.x, a.y, a.z), d.x * ph.gx + d.y * ph.gy + d.z * ph.gz);
}

"#;

/// The fixed part of the WGSL: the uniform, the TPMS forms, the
/// honeycomb's folded rounded polygon and the frame, as in the CPU code
/// (`tpms.rs`, `honeycomb.rs`, `lattice.rs`, `frame.rs`).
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

// The phases at a point of the lattice frame and their gradients there.
struct PorousPhase {
    at: vec3<f32>,
    gx: vec3<f32>,
    gy: vec3<f32>,
    gz: vec3<f32>,
};

fn porous_even(q: vec3<f32>, k: vec3<f32>) -> PorousPhase {
    return PorousPhase(
        q * k,
        vec3<f32>(k.x, 0.0, 0.0),
        vec3<f32>(0.0, k.y, 0.0),
        vec3<f32>(0.0, 0.0, k.z),
    );
}

fn porous_clamp(v: f32, low: f32, high: f32) -> f32 {
    return max(min(v, high), low);
}

fn porous_smoothstep(start: f32, end: f32, v: f32) -> f32 {
    let t = min(max((v - start) / (end - start), 0.0), 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// The TPMS solid field at a point of the lattice frame, which side of the
// middle surface it lies on, and by how much the wall is thicker there.
fn porous_tpms(q: vec3<f32>, pz: Porous) -> vec3<f32> {
    let f = porous_mixed(q, porous_phase(q, pz), pz);
    let longest = max(max(pz.cell.x, pz.cell.y), pz.cell.z);
    let side = f.x / max(length(f.yzw), 1e-6 * PorousTau / longest);
    let grown = porous_grown(q, pz);
    let form = u32(pz.form.x + 0.5);
    if (form == 0u) {
        return vec3<f32>(abs(side) - 0.5 * (pz.form.y + grown), side, grown);
    }
    if (form == 1u) {
        return vec3<f32>(side - 0.5 * grown, side, grown);
    }
    return vec3<f32>(side, side, 0.0);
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

// The place in the plane of a honeycomb's cells, in the lengths of its
// even lattice, and the gradients of its two coordinates.
struct PorousAcross {
    u: vec2<f32>,
    x: vec3<f32>,
    y: vec3<f32>,
};

// A honeycomb at a point: the solid field, the side, half the width of
// the nearest channel, its wall, by how much that is thicker, and the
// middle of its cell in the lattice frame.
struct PorousChannel {
    solid: f32,
    side: f32,
    half: f32,
    wall: f32,
    grown: f32,
    centre: vec3<f32>,
};

// The honeycomb solid field: minus the distance to the nearest channel.
fn porous_honeycomb(q3: vec3<f32>, pz: Porous) -> PorousChannel {
    let shape = u32(pz.form.x + 0.5);
    let j = porous_across(q3, pz);
    let folded = porous_fold(j.u, shape, pz);
    let c = j.u - folded.xy;
    var out: PorousChannel;
    out.centre = porous_centre(q3, c, j, pz);
    out.grown = porous_grown(out.centre, pz);
    out.wall = pz.form.y + out.grown;
    // How the cell lies in space: its true offsets are those of the even
    // lattice through the triangle [[a, 0], [b, d]].
    let a = length(j.x);
    let b = dot(j.x, j.y) / a;
    let d = sqrt(max(dot(j.y, j.y) - b * b, 1e-30));
    let flip = select(1.0, -1.0, folded.z > 0.5);
    let n = porous_edges(shape);
    var edges: array<vec3<f32>, 6>;
    var half = 1e30;
    for (var i = 0u; i < n; i = i + 1u) {
        let e = porous_edge(shape, i, pz);
        let to = vec2<f32>(a * e.x + b * e.y, d * e.y);
        let l = length(to);
        edges[i] = vec3<f32>(flip * to / l, e.z / l - 0.5 * out.wall);
        half = min(half, edges[i].z);
    }
    out.half = half;
    out.side = select(out.wall, -half, porous_cell_b(c, folded.z, pz));
    if (half <= 0.0) {
        out.solid = -0.5 * out.wall;
        return out;
    }
    let fillet = min(pz.form.z, 0.999 * half);
    let across = folded.x / a;
    let q = vec2<f32>(across, (folded.y - b * across) / d);
    var inside = -1e30;
    for (var i = 0u; i < n; i = i + 1u) {
        edges[i].z = edges[i].z - fillet;
        inside = max(inside, dot(edges[i].xy, q) - edges[i].z);
    }
    var away = inside;
    if (inside > 0.0) {
        away = 1e30;
        for (var i = 0u; i < n; i = i + 1u) {
            let e0 = edges[i];
            let e1 = edges[(i + 1u) % n];
            let e2 = edges[(i + 2u) % n];
            let v0 = porous_corner(e0.xy, e0.z, e1.xy, e1.z);
            let v1 = porous_corner(e1.xy, e1.z, e2.xy, e2.z);
            away = min(away, porous_segment(q, v0, v1));
        }
    }
    out.solid = fillet - away;
    return out;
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

// The shortest cell at a world point (a honeycomb's: across its channels).
fn porous_shortest(p: vec3<f32>, pz: Porous) -> f32 {
    let ph = porous_phase(porous_in_frame(p, pz), pz);
    let across = max(dot(ph.gx, ph.gx), dot(ph.gy, ph.gy));
    let along = select(dot(ph.gz, ph.gz), 0.0, pz.cell.w > 0.5);
    return PorousTau / sqrt(max(across, max(along, 1e-30)));
}

// A world point in the lattice frame.
fn porous_in_frame(p: vec3<f32>, pz: Porous) -> vec3<f32> {
    let d = p - pz.origin.xyz;
    return vec3<f32>(dot(pz.ax.xyz, d), dot(pz.ay.xyz, d), dot(pz.az.xyz, d));
}
"#;

/// The phases and curves of a zone without a grading.
const PLAIN: &str = r#"
fn porous_phase(q: vec3<f32>, pz: Porous) -> PorousPhase {
    return porous_even(q, PorousTau / max(pz.cell.xyz, vec3<f32>(1e-30)));
}

fn porous_grown(q: vec3<f32>, pz: Porous) -> f32 {
    return 0.0;
}

fn porous_mixed(q: vec3<f32>, ph: PorousPhase, pz: Porous) -> vec4<f32> {
    return porous_type(ph) - vec4<f32>(pz.form.z, 0.0, 0.0, 0.0);
}

fn porous_across(q: vec3<f32>, pz: Porous) -> PorousAcross {
    return PorousAcross(q.xy, vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0));
}

fn porous_centre(q: vec3<f32>, c: vec2<f32>, first: PorousAcross, pz: Porous) -> vec3<f32> {
    return vec3<f32>(c, q.z);
}
"#;

/// What every graded zone shares: the uniform with its numbers, profiles,
/// distances, phase tables, cells round an axis and the middle of a
/// honeycomb's cell ([`crate::grade`], [`crate::phase`],
/// [`crate::lattice`]).
const GRADED: &str = r#"
struct PorousGrade {
    rows: array<vec4<f32>, PorousGradeRows>,
};

// Entry `i` of pairs from row `row` on.
fn porous_pair(row: u32, i: u32) -> vec2<f32> {
    let v = pg.rows[row + i / 2u];
    return select(v.xy, v.zw, i % 2u == 1u);
}

fn porous_profile(i: u32, v: f32) -> f32 {
    let row = 4u + PorousProfileRows * i;
    let a = pg.rows[row];
    let b = pg.rows[row + 1u];
    if (a.x > 2.5) {
        var last = porous_pair(row + 2u, 0u);
        if (v <= last.x) {
            return last.y;
        }
        let n = u32(b.z + 0.5);
        for (var k = 1u; k < n; k = k + 1u) {
            let to = porous_pair(row + 2u, k);
            if (v < to.x) {
                return last.y + (to.y - last.y) * (v - last.x) / (to.x - last.x);
            }
            last = to;
        }
        return last.y;
    }
    var t = clamp((v - a.y) / (a.z - a.y), 0.0, 1.0);
    if (a.x > 1.5) {
        t = t * t * (3.0 - 2.0 * t);
    } else if (a.x > 0.5) {
        t = pow(t, b.y);
    }
    return a.w + (b.x - a.w) * t;
}

fn porous_distance(i: u32, q: vec3<f32>) -> f32 {
    let a = pg.rows[PorousDistances + 2u * i];
    let b = pg.rows[PorousDistances + 2u * i + 1u];
    let d = q - a.xyz;
    if (a.w < 0.5) {
        return length(d);
    }
    if (a.w < 1.5) {
        return length(cross(d, b.xyz));
    }
    if (a.w < 2.5) {
        return abs(dot(d, b.xyz));
    }
    return length(vec2<f32>(max(length(cross(d, b.xyz)) - b.w, 0.0), dot(d, b.xyz)));
}

// The phase of axis `axis` at `v` on it, and its slope.
fn porous_table(axis: u32, v: f32) -> vec2<f32> {
    let row = PorousTables + PorousTableRows * axis;
    let lo = pg.rows[row].x;
    let step = pg.rows[row].y;
    let last = PorousTable - 1u;
    let at = (v - lo) / step;
    if (at <= 0.0 || at >= f32(last)) {
        let i = select(0u, last, at > 0.0);
        let n = porous_pair(row + 1u, i);
        return vec2<f32>(n.x + n.y * (v - lo - f32(i) * step), n.y);
    }
    let i = min(u32(at), last - 1u);
    let t = at - f32(i);
    let n0 = porous_pair(row + 1u, i);
    let n1 = porous_pair(row + 1u, i + 1u);
    let d0 = n0.y * step;
    let d1 = n1.y * step;
    let rise = n1.x - n0.x;
    let c = 3.0 * rise - 2.0 * d0 - d1;
    let d = d0 + d1 - 2.0 * rise;
    return vec2<f32>(
        n0.x + t * (d0 + t * (c + t * d)),
        (d0 + t * (2.0 * c + 3.0 * t * d)) / step,
    );
}

// Phases of cells round the z axis.
fn porous_round(q: vec3<f32>) -> PorousPhase {
    let k = pg.rows[0];
    let r = max(length(q.xy), 1e-6 / k.x);
    let e = q.xy / r;
    return PorousPhase(
        vec3<f32>(k.x * r, k.w * atan2(q.y, q.x), k.z * q.z),
        vec3<f32>(k.x * e, 0.0),
        vec3<f32>(-e.y, e.x, 0.0) * (k.w / r),
        vec3<f32>(0.0, 0.0, k.z),
    );
}

fn porous_across(q: vec3<f32>, pz: Porous) -> PorousAcross {
    let ph = porous_phase(q, pz);
    let s = pz.cell.xy / PorousTau;
    return PorousAcross(ph.at.xy * s, ph.gx * s.x, ph.gy * s.y);
}

// The middle of the cell round `c` in the plane of the cells through `q`:
// a few of Newton's steps from there.
fn porous_centre(q: vec3<f32>, c: vec2<f32>, first: PorousAcross, pz: Porous) -> vec3<f32> {
    var at = q;
    var j = first;
    for (var step = 0u; step < 3u; step = step + 1u) {
        if (step > 0u) {
            j = porous_across(at, pz);
        }
        var off = j.u - c;
        let around = pg.rows[0].w * pz.cell.y;
        if (around > 0.0) {
            off.y = off.y - around * round(off.y / around);
        }
        let xx = dot(j.x, j.x);
        let xy = dot(j.x, j.y);
        let yy = dot(j.y, j.y);
        let det = xx * yy - xy * xy;
        let l = vec2<f32>(yy * off.x - xy * off.y, xx * off.y - xy * off.x) / det;
        at = at - l.x * j.x - l.y * j.y;
    }
    return at;
}
"#;

/// Solved phases: what they differ from even ones by, a quadratic
/// B-spline through the texture `porous_phases` ([`PhaseGrid`]).
const SOLVED: &str = r#"
fn porous_solved(q: vec3<f32>, even: PorousPhase) -> PorousPhase {
    let step = pg.rows[1].w;
    let nodes = pg.rows[2].xyz;
    let t = clamp((q - pg.rows[1].xyz) / step, vec3<f32>(0.5), nodes - 1.5);
    let i = min(floor(t + 0.5), nodes - 2.0);
    let f = t - i;
    let base = vec3<i32>(i) - 1;
    let w = array<vec3<f32>, 3>(
        0.5 * (0.5 - f) * (0.5 - f),
        0.75 - f * f,
        0.5 * (0.5 + f) * (0.5 + f),
    );
    let s = array<vec3<f32>, 3>((f - 0.5) / step, -2.0 * f / step, (f + 0.5) / step);
    var ph = even;
    for (var n = 0; n < 27; n = n + 1) {
        let o = vec3<i32>(n % 3, (n / 3) % 3, n / 9);
        let v = textureLoad(porous_phases, base + o, 0).xyz;
        let a = vec3<f32>(w[o.x].x, w[o.y].y, w[o.z].z);
        let g = vec3<f32>(s[o.x].x * a.y * a.z, a.x * s[o.y].y * a.z, a.x * a.y * s[o.z].z);
        ph.at = ph.at + a.x * a.y * a.z * v;
        ph.gx = ph.gx + v.x * g;
        ph.gy = ph.gy + v.y * g;
        ph.gz = ph.gz + v.z * g;
    }
    return ph;
}
"#;

const UNBLENDED: &str = r#"
fn porous_mixed(q: vec3<f32>, ph: PorousPhase, pz: Porous) -> vec4<f32> {
    return porous_type(ph) - vec4<f32>(pz.form.z, 0.0, 0.0, 0.0);
}
"#;

/// Two types, each over its steepness, by the weight of the second.
const BLENDED: &str = r#"
fn porous_mixed(q: vec3<f32>, ph: PorousPhase, pz: Porous) -> vec4<f32> {
    let more = pg.rows[3];
    let a = (porous_type(ph) - vec4<f32>(pz.form.z, 0.0, 0.0, 0.0)) / more.x;
    let b = (porous_type_b(ph) - vec4<f32>(more.z, 0.0, 0.0, 0.0)) / more.y;
    let w = porous_weight(q, pz);
    let h = pg.rows[2].w;
    let change = vec3<f32>(
        porous_weight(q + vec3<f32>(h, 0.0, 0.0), pz) - porous_weight(q - vec3<f32>(h, 0.0, 0.0), pz),
        porous_weight(q + vec3<f32>(0.0, h, 0.0), pz) - porous_weight(q - vec3<f32>(0.0, h, 0.0), pz),
        porous_weight(q + vec3<f32>(0.0, 0.0, h), pz) - porous_weight(q - vec3<f32>(0.0, 0.0, h), pz),
    ) / (2.0 * h);
    return mix(a, b, w) + vec4<f32>(0.0, (b.x - a.x) * change);
}
"#;

/// The distance to the housing's wall at a point of the lattice frame.
const WALL: &str = r#"
fn porous_wall(q: vec3<f32>, pz: Porous) -> f32 {
    let p = pz.origin.xyz + pz.ax.xyz * q.x + pz.ay.xyz * q.y + pz.az.xyz * q.z;
    return max(porous_housing(p).x, 0.0);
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
        return porous_honeycomb(q, pz).solid;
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
    // The ramp ends at a thickness; a network's struts grow by it.
    var extra = ph.join.z;
    if (pz.cell.w > 0.5) {
        let c = porous_honeycomb(q, pz);
        walls = c.solid;
        side = c.side;
        extra = max(extra - c.grown, 0.0);
        if (ph.more.x > 0.0) {
            let m = c.centre;
            let at = pz.origin.xyz + pz.ax.xyz * m.x + pz.ay.xyz * m.y + pz.az.xyz * m.z;
            let open = porous_housing(at).x - ph.join.w;
            if (open < (2.0 * ph.more.x - 1.0) * c.half) {
                walls = min(walls, -0.5 * c.wall);
            }
        }
    } else {
        let t = porous_tpms(q, pz);
        walls = t.x;
        side = t.y;
        if (pz.form.x < 0.5) {
            extra = max(extra - t.z, 0.0);
        }
    }
    if (ph.join.y > 0.0) {
        let t = clamp(wall / ph.join.y, 0.0, 1.0);
        walls = walls - 0.5 * extra * (1.0 - t * t * (3.0 - 2.0 * t));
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
    use crate::file::Zone;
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
        let alone = |z: &Zone| Lattice::piece(z, [1; 3], None).expect("a lattice");
        let p = params(&alone(&s.zones[0]));
        assert_eq!(p[3], 1.0);
        assert!((p[10] - 1.27).abs() < 1e-6);
        assert!((p[8] - 1.27).abs() < 1e-6 && (p[5] - 0.1016).abs() < 1e-6);
        assert_eq!(&p[12..15], &[1.0, 0.0, 0.0]);
        let tpms = crate::file::read(crate::file::starter("tpms").expect("tpms")).expect("reads");
        let p = params(&alone(&tpms.zones[0]));
        assert_eq!((p[0], p[3], p[4], p[5]), (5.0, 0.0, 0.0, 0.4));
        let code = shader(&alone(&tpms.zones[0]));
        assert!(!code.contains("pg.") && !code.contains("porous_phases"));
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
    /// built-in type, a typed formula, a honeycomb and every way of
    /// grading them, alone and in a housing, so MurmelCraft never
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
        // Gradings: every kind of phase, wall and blend.
        let grade = |family: &str, more: &str| {
            let text = crate::file::starter(family).expect("starter");
            texts.push(format!(
                "{}{more}",
                text.replace("\"1.0\"", "\"1.2\"").replace(
                    "[[zone]]",
                    "[[datum]]\nname = \"Hot spot\"\npoint = [1, 2, 3]\n[[zone]]"
                )
            ));
        };
        let mut grade = grade;
        let curve = "{ kind = \"power\", over = [0, 5], from = 1, to = 2, exponent = 1.5 }";
        grade(
            "tpms",
            &format!(
                "[zone.grade.thickness]\nx = {curve}\nformula = \"clamp(d_hot_spot, 0, 1) + smoothstep(0, 1, r)^2\"\n[zone.grade.cell]\nz = {curve}\n[zone.grade.blend]\ntype = \"schwarz_p\"\nweight = {{ z = {curve} }}\n"
            ),
        );
        grade(
            "tpms",
            "[zone.grade.cell]\nformula = \"1 + 0.1*r*mix(1, 2, 0.5)\"\n[zone.frame]\ncylindrical = { around = 12 }\n",
        );
        grade(
            "honeycomb",
            &format!(
                "[zone.grade.thickness]\nr = {curve}\n[zone.grade.cell]\nr = {curve}\n[zone.frame]\ncylindrical = {{ around = 12 }}\n"
            ),
        );
        grade(
            "honeycomb",
            "[zone.grade.cell]\nformula = { x = \"1 + 0.1*z\" }\n",
        );
        const GRADE_HOST: [&str; 2] = [
            "@group(0) @binding(4) var<uniform> pg: PorousGrade;\n",
            "@group(0) @binding(5) var porous_phases: texture_3d<f32>;\n",
        ];
        const HOST: &str = "@group(0) @binding(1) var porous_grid: texture_3d<f32>;\n@group(0) @binding(2) var porous_sampler: sampler;\n@group(0) @binding(3) var<uniform> ph: PorousHousing;\n";
        let zones: Vec<Zone> = texts
            .iter()
            .flat_map(|t| {
                crate::file::read(t)
                    .unwrap_or_else(|e| panic!("{e:?}"))
                    .zones
            })
            .collect();
        let lattices: Vec<Lattice> = zones
            .iter()
            .map(|z| Lattice::piece(z, [2; 3], None).unwrap_or_else(|e| panic!("{e}")))
            .collect();
        assert_eq!(
            lattices.iter().filter(|l| phase_grid(l).is_some()).count(),
            2
        );
        let codes = lattices
            .iter()
            .flat_map(|l| [shader(l), format!("{}{HOST}", housed_shader(l))]);
        for mut code in codes {
            for (what, host) in ["struct PorousGrade", "porous_phases"]
                .iter()
                .zip(GRADE_HOST)
            {
                if code.contains(what) {
                    code += host;
                }
            }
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
