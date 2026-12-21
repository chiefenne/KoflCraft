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

use crate::expr::Formula;
use crate::file::{Generator, Zone};
use crate::honeycomb::CellShape;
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

/// The WGSL of a zone: `porous_raw` for its type and [`LIBRARY`].
/// Honeycombs get a `porous_raw` that is never called.
pub fn shader(zone: &Zone) -> String {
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

// The TPMS solid field at a point of the lattice frame.
fn porous_tpms(q: vec3<f32>, pz: Porous) -> f32 {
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
    if (form == 0u) {
        return abs(f / gn) - 0.5 * pz.form.y;
    }
    if (form == 1u) {
        return (f - pz.form.z) / gn;
    }
    return f / gn;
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

// Where the lines n·x = da and m·x = db meet.
fn porous_corner(n: vec2<f32>, da: f32, m: vec2<f32>, db: f32) -> vec2<f32> {
    let det = n.x * m.y - n.y * m.x;
    return vec2<f32>(da * m.y - db * n.y, n.x * db - m.x * da) / det;
}

// The solid field at a world point: below zero in the walls.
fn porous_solid(p: vec3<f32>, pz: Porous) -> f32 {
    let d = p - pz.origin.xyz;
    let q = vec3<f32>(dot(pz.ax.xyz, d), dot(pz.ay.xyz, d), dot(pz.az.xyz, d));
    if (pz.cell.w > 0.5) {
        return porous_honeycomb(q, pz);
    }
    return porous_tpms(q, pz);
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

    /// Invariant: the generated WGSL parses and validates for every
    /// built-in type, a typed formula and a honeycomb, so MurmelCraft never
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
        for text in texts {
            let s = crate::file::read(&text).unwrap_or_else(|e| panic!("{e:?}"));
            let code = format!(
                "{}\n@group(0) @binding(0) var<uniform> pz: Porous;\n@fragment fn main(@builtin(position) p: vec4<f32>) -> @location(0) vec4<f32> {{ return vec4<f32>(porous_solid(p.xyz, pz)); }}\n",
                shader(&s.zones[0])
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
