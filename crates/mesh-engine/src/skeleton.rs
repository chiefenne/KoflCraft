//! The FoehnCraft boundary-condition skeleton (BC-05): a case file that
//! names every patch of a map with the FoehnCraft type its role maps to and
//! leaves every physical value to FoehnCraft. KoflCraft never writes a
//! value (no velocity, no pressure, no fluid): the lines that need one are
//! comments marked `TODO`, and a patch without a role gets an empty table,
//! so `foehn flow --check` refuses the file until a person or an agent has
//! decided. This keeps one source of truth for physics (FoehnCraft) and one
//! for geometry and names (KoflCraft). The skeleton of a block topology also
//! names the regions of a mesh with several materials (MD-07).

use std::fmt::Write;

use mesh_core::units::Units;
use mesh_io::handoff::Pairing;
use serde::Serialize;

use crate::block::{PatchFile, TopologyFile, ZoneFile, ZoneKind};
use crate::patches::{Motion, PatchMap, PatchRole, PatchSurface};
use crate::{EngineError, ErrorCode};

pub const SKELETON_FORMAT: &str = "koflcraft.bc-skeleton";
/// The FoehnCraft case format the skeleton is written in.
pub const FOEHNCRAFT_CASE_FORMAT: &str = "0.7";

/// What the skeleton says about one patch.
#[derive(Clone, Debug, Serialize)]
pub struct SkeletonPatch {
    pub name: String,
    pub role: PatchRole,
    /// The FoehnCraft type written, `null` when the role gives none.
    pub foehncraft_type: Option<&'static str>,
    /// The values FoehnCraft still needs (comments in the file).
    pub todo: Vec<&'static str>,
}

/// What the skeleton says about one cell zone of a mesh with several
/// materials.
#[derive(Clone, Debug, Serialize)]
pub struct SkeletonRegion {
    pub name: String,
    pub kind: ZoneKind,
    pub material: Option<String>,
    /// The values FoehnCraft still needs (comments in the file).
    pub todo: Vec<&'static str>,
}

/// The skeleton text and what it leaves open.
#[derive(Clone, Debug, Serialize)]
pub struct Skeleton {
    pub format: &'static str,
    pub case_format: &'static str,
    pub mesh: String,
    /// The regions of a mesh with several materials; empty from a surface.
    pub regions: Vec<SkeletonRegion>,
    pub patches: Vec<SkeletonPatch>,
    /// Patches without a FoehnCraft type: set their roles first.
    pub needs_role: Vec<String>,
    #[serde(skip)]
    pub text: String,
}

/// TOML basic string with escapes.
fn quoted(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            c if (c as u32) < 0x20 || c == '\u{7f}' => {
                let _ = write!(out, "\\u{:04X}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn todo(role: PatchRole) -> &'static [(&'static str, &'static str)] {
    match role {
        PatchRole::Inlet => &[(
            "normal_velocity",
            "m/s into the domain; or `velocity`, `profile`, `table` (foehn schema)",
        )],
        PatchRole::Outlet => &[(
            "pressure",
            "Pa, absolute; relative to the operating pressure with `[fluid] pressure_values = \"gauge\"`",
        )],
        _ => &[],
    }
}

fn fmt3(v: [f64; 3]) -> String {
    format!("[{:.6e}, {:.6e}, {:.6e}]", v[0], v[1], v[2])
}

/// A vector as TOML, every number to the last digit it has.
fn exact3(v: [f64; 3]) -> String {
    format!("[{:?}, {:?}, {:?}]", v[0], v[1], v[2])
}

fn named(mesh: &str) -> Result<(), EngineError> {
    if mesh.is_empty() {
        return Err(EngineError::new(
            ErrorCode::InvalidArguments,
            "mesh must name the mesh file the case reads",
        ));
    }
    Ok(())
}

/// The head of the case file, up to the mesh it reads.
fn header(mesh: &str, source: &str) -> String {
    format!(
        "# FoehnCraft boundary-condition skeleton, written by KoflCraft {} (BC-05).\n\
         #\n\
         # KoflCraft names the patches and their types; it sets no physical value.\n\
         # Fill in every TODO with FoehnCraft (`foehn flow CASE.toml --check` names what is missing).\n\
         # {source}\n\
         \n\
         case_format = {}\n\
         \n\
         [mesh]\n\
         file = {}\n\
         \n",
        env!("CARGO_PKG_VERSION"),
        quoted(FOEHNCRAFT_CASE_FORMAT),
        quoted(mesh)
    )
}

/// The table of one patch: its type, the partner and motion of a periodic
/// one (the motion on the `first` of the two, in metres as the mesh is),
/// and the values left open.
fn boundary(
    t: &mut String,
    name: &str,
    role: PatchRole,
    periodic: Option<&Pairing>,
    units: Units,
    first: bool,
) -> (Option<&'static str>, Vec<&'static str>) {
    // patch names are bare TOML keys (letters, digits, `_`, `-`; FC-04)
    let _ = writeln!(t, "[boundary.{name}]");
    let kind = role.foehncraft_type();
    let mut open = Vec::new();
    let Some(k) = kind else {
        let _ = writeln!(
            t,
            "# TODO type: the role is {}; give the patch a role (wall, inlet, outlet, \
             symmetry, periodic) with patch.set_role and write the skeleton again.",
            format!("{role:?}").to_lowercase()
        );
        return (None, vec!["type"]);
    };
    let _ = writeln!(t, "type = {}", quoted(k));
    // a periodic patch: its partner, and on the first of the two in the map
    // the motion onto it, which FoehnCraft takes from one side only: a
    // translation, or a turn (FC-13; FoehnCraft's keys since its PR 425)
    if let Some(pairing) = periodic {
        let _ = writeln!(t, "partner = {}", quoted(&pairing.partner));
        match pairing.motion.scaled(units.metres()) {
            _ if !first => {
                let _ = writeln!(
                    t,
                    "# the motion of the pair is given on {}",
                    pairing.partner
                );
            }
            Motion::Translation(v) => {
                let _ = writeln!(t, "translation = {}", fmt3(v));
            }
            Motion::Rotation {
                point,
                axis,
                angle_deg,
            } => {
                // full precision: FoehnCraft matches the turned faces
                // within 1e-6 of their size
                let _ = writeln!(t, "rotation_origin = {}", exact3(point));
                let _ = writeln!(t, "rotation_axis = {}", exact3(axis));
                let _ = writeln!(t, "rotation_angle = {angle_deg:?}");
                let _ = writeln!(
                    t,
                    "# FoehnCraft pairs turned faces for steady laminar flow and passive scalars (it names what else it refuses)"
                );
            }
        }
    }
    for (key, note) in todo(role) {
        let _ = writeln!(t, "# TODO {key} = …  ({note})");
        open.push(*key);
    }
    (kind, open)
}

/// The skeleton of the case of a block topology: the boundary conditions of
/// its patches and, where its zones say what they are (MD-07), one region
/// per zone. A fluid that has neither an inlet nor an outlet but a periodic
/// pair is driven through that pair, and the skeleton says so.
pub fn topology_skeleton(file: &TopologyFile, mesh: &str) -> Result<Skeleton, EngineError> {
    named(mesh)?;
    let mut t = header(
        mesh,
        &format!("From a block topology of {} blocks.", file.blocks.len()),
    );
    let role = |p: &PatchFile| p.role.unwrap_or_else(|| PatchRole::from_name(&p.name));
    // the zones a patch belongs to: the domains of the blocks at its faces
    let on_zone = |p: &PatchFile, zone: &str| {
        p.faces.iter().any(|f| {
            file.blocks
                .iter()
                .any(|b| b.domain == zone && f.iter().all(|v| b.vertices.contains(v)))
        })
    };
    let has = |zone: &str, roles: &[PatchRole]| {
        file.patches
            .iter()
            .any(|p| roles.contains(&role(p)) && on_zone(p, zone))
    };
    let fluids: Vec<&ZoneFile> = file
        .zones
        .iter()
        .filter(|z| z.kind != ZoneKind::Solid)
        .collect();
    let through = [PatchRole::Inlet, PatchRole::Outlet];
    let driven: Vec<&str> = fluids
        .iter()
        .filter(|z| !has(&z.name, &through) && has(&z.name, &[PatchRole::Periodic]))
        .map(|z| z.name.as_str())
        .collect();
    let thermal = file.zones.iter().any(|z| z.kind == ZoneKind::Solid);
    // the fluid of the case: the one that flows through, else the first
    let main = fluids
        .iter()
        .find(|z| has(&z.name, &through))
        .or(fluids.first());
    match main.and_then(|z| z.material.as_ref()) {
        Some(m) => {
            let _ = writeln!(t, "[fluid]\nmaterial = {}", quoted(m));
            let _ = writeln!(
                t,
                "# TODO temperature = …  (K; the properties are taken there)"
            );
        }
        None => {
            let _ = writeln!(t, "# TODO [fluid]: density (kg/m³) and viscosity (Pa s).");
        }
    }
    let mut stated = Vec::new();
    for z in file.zones.iter().filter(|z| z.kind == ZoneKind::Solid) {
        if let Some(m) = &z.material
            && !stated.contains(&m)
        {
            stated.push(m);
            let _ = writeln!(
                t,
                "\n[materials.{}]\nkind = \"solid\"\n\
                 # TODO density = …  (kg/m³)\n\
                 # TODO specific_heat = …  (J/(kg K))\n\
                 # TODO conductivity = …  (W/(m K))",
                quoted(m)
            );
        }
    }
    let mut regions = Vec::with_capacity(file.zones.len());
    for z in &file.zones {
        let kind = match z.kind {
            ZoneKind::Fluid => "fluid",
            ZoneKind::Porous => "porous",
            ZoneKind::Solid => "solid",
        };
        let _ = writeln!(
            t,
            "\n[regions.{}]\nkind = {}\nzones = [{}]",
            z.name,
            quoted(kind),
            quoted(&z.name)
        );
        let mut open = Vec::new();
        match &z.material {
            Some(m) => {
                let _ = writeln!(t, "material = {}", quoted(m));
            }
            None => {
                let _ = writeln!(t, "# TODO material = …");
                open.push("material");
            }
        }
        if z.kind != ZoneKind::Solid && main.is_some_and(|m| m.name != z.name) {
            let _ = writeln!(
                t,
                "# TODO temperature = …  (K; the properties are taken there)"
            );
            open.push("temperature");
        }
        if z.kind == ZoneKind::Porous {
            let _ = writeln!(
                t,
                "# TODO porous = …  (the resistance: viscous and inertial, or a honeycomb)"
            );
            open.push("porous");
        }
        regions.push(SkeletonRegion {
            name: z.name.clone(),
            kind: z.kind,
            material: z.material.clone(),
            todo: open,
        });
    }
    if thermal {
        let _ = writeln!(
            t,
            "\n[energy]\n# TODO initial = …  (K; the temperature the run starts from)"
        );
    }
    let mut patches = Vec::with_capacity(file.patches.len());
    let mut needs_role = Vec::new();
    for (i, p) in file.patches.iter().enumerate() {
        let r = role(p);
        let first = p.periodic.as_ref().is_none_or(|pairing| {
            file.patches
                .iter()
                .position(|q| q.name == pairing.partner)
                .is_none_or(|o| o > i)
        });
        t.push('\n');
        let (kind, mut open) = boundary(
            &mut t,
            &p.name,
            r,
            p.periodic.as_ref(),
            file.units.unwrap_or(Units::Metres),
            first,
        );
        if kind.is_none() {
            needs_role.push(p.name.clone());
        }
        if r == PatchRole::Periodic && first && driven.iter().any(|z| on_zone(p, z)) {
            let _ = writeln!(
                t,
                "# TODO mass_flow = …  (kg/s through the pair along the translation; or `pressure_gradient`, Pa/m: \
                 this fluid has no inlet, the pair drives it)"
            );
            open.push("mass_flow");
            if thermal {
                let _ = writeln!(
                    t,
                    "[boundary.{}.energy]\nperiodic = \"heat-flux\"\n\
                     # TODO bulk_temperature = …  (K; the mean temperature of the fluid in this piece)",
                    p.name
                );
                open.push("bulk_temperature");
            }
        }
        if thermal && r == PatchRole::Inlet {
            let _ = writeln!(
                t,
                "[boundary.{}.energy]\n# TODO temperature = …  (K of the fluid that comes in)",
                p.name
            );
            open.push("temperature");
        }
        patches.push(SkeletonPatch {
            name: p.name.clone(),
            role: r,
            foehncraft_type: kind,
            todo: open,
        });
    }
    Ok(Skeleton {
        format: SKELETON_FORMAT,
        case_format: FOEHNCRAFT_CASE_FORMAT,
        mesh: mesh.to_string(),
        regions,
        patches,
        needs_role,
        text: t,
    })
}

impl PatchSurface {
    /// The skeleton of the boundary conditions of `map`, for a mesh file
    /// `mesh` (the path written into `[mesh] file`). `units` is the unit of
    /// the surface and of the motions of the map; the case is in metres.
    pub fn bc_skeleton(
        &self,
        map: &PatchMap,
        mesh: &str,
        units: Units,
    ) -> Result<Skeleton, EngineError> {
        named(mesh)?;
        let summary = self.summary(map)?;
        let mut t = header(mesh, &format!("Surface sha256: {}", summary.source_sha256));
        let _ = writeln!(t, "# TODO [fluid]: density (kg/m³) and viscosity (Pa s).");
        let mut patches = Vec::with_capacity(summary.patches.len());
        let mut needs_role = Vec::new();
        for (i, p) in summary.patches.iter().enumerate() {
            let _ = writeln!(t);
            let mut evidence = format!(
                "# {}: {} facets, area {:.6e} {}²",
                p.name,
                p.facets,
                p.area,
                units.name()
            );
            if let Some(n) = p.normal
                && p.max_normal_deviation_deg < 1.0
            {
                let _ = write!(evidence, ", plane with normal {}", fmt3(n));
            }
            if let Some([lo, hi]) = p.bounds {
                let mid = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
                let _ = write!(
                    evidence,
                    ", centre of bounds {} {}",
                    fmt3(mid),
                    units.name()
                );
            }
            let _ = writeln!(t, "{evidence}");
            let first = p.periodic.as_ref().is_none_or(|pairing| {
                summary
                    .patches
                    .iter()
                    .position(|q| q.name == pairing.partner)
                    .is_none_or(|o| o > i)
            });
            let (kind, open) = boundary(&mut t, &p.name, p.role, p.periodic.as_ref(), units, first);
            if kind.is_none() {
                needs_role.push(p.name.clone());
            }
            patches.push(SkeletonPatch {
                name: p.name.clone(),
                role: p.role,
                foehncraft_type: kind,
                todo: open,
            });
        }
        Ok(Skeleton {
            format: SKELETON_FORMAT,
            case_format: FOEHNCRAFT_CASE_FORMAT,
            mesh: mesh.to_string(),
            regions: Vec::new(),
            patches,
            needs_role,
            text: t,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::quoted;

    #[test]
    fn quoting_escapes() {
        assert_eq!(quoted("a\"b\\c\n"), "\"a\\\"b\\\\c\\u000A\"");
    }
}
