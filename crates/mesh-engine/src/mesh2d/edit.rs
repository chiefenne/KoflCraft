//! Changes to the names of a section (PL-07, PL-08, PL-25): the engineer
//! renames boundaries, gives them roles, marks bodies as moving, joins
//! boundaries, splits one into its stretches, or picks single edges.

use mesh_algorithms::mesh2d::P2;
use mesh_core::patch::handoff_name;
use serde::{Deserialize, Serialize};

use super::{Boundary, Section, invalid};
use crate::EngineError;
use crate::patches::PatchRole;

/// One change of a section.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Change {
    Rename {
        from: String,
        to: String,
    },
    Role {
        name: String,
        role: PatchRole,
    },
    /// May be moved between runs (PL-25), or not.
    Moving {
        name: String,
        moving: bool,
    },
    /// Several boundaries become one.
    Join {
        names: Vec<String>,
        to: String,
    },
    /// A boundary becomes one boundary for each connected stretch of it:
    /// `name_1`, `name_2`, … in the order round the loops.
    Split {
        name: String,
    },
    /// The edge nearest to a point becomes (part of) the boundary `to`.
    Pick {
        at: P2,
        to: String,
    },
}

fn find(section: &Section, name: &str) -> Result<usize, EngineError> {
    section
        .boundaries
        .iter()
        .position(|b| b.name == name)
        .ok_or_else(|| {
            invalid(format!(
                "the section has no boundary {name}; it has {}",
                section
                    .boundaries
                    .iter()
                    .map(|b| b.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        })
}

fn fresh(section: &Section, name: &str) -> Result<(), EngineError> {
    if name.is_empty() || handoff_name(name) != name {
        return Err(invalid(format!(
            "{name:?} is not a name for a boundary: letters, digits, _ and - make one"
        )));
    }
    if section.boundaries.iter().any(|b| b.name == name) {
        return Err(invalid(format!(
            "the section has a boundary {name} already"
        )));
    }
    Ok(())
}

/// Apply one change. The section is unchanged when it is refused.
pub fn apply(section: &mut Section, change: &Change) -> Result<(), EngineError> {
    match change {
        Change::Rename { from, to } => {
            let b = find(section, from)?;
            if from != to {
                fresh(section, to)?;
            }
            section.boundaries[b].name = to.clone();
            section.boundaries[b].why = None;
        }
        Change::Role { name, role } => {
            let b = find(section, name)?;
            if matches!(role, PatchRole::Periodic | PatchRole::Interface) {
                return Err(invalid(
                    "the roles of a section are wall, inlet, outlet, symmetry and unspecified; periodic pairs and interfaces are not built in 2D yet",
                ));
            }
            section.boundaries[b].role = *role;
            section.boundaries[b].why = None;
        }
        Change::Moving { name, moving } => {
            let b = find(section, name)?;
            if *moving && section.boundaries[b].role != PatchRole::Wall {
                return Err(invalid(format!(
                    "{name} is not a wall: only walls (inner bodies, vanes) move"
                )));
            }
            section.boundaries[b].moving = *moving;
        }
        Change::Join { names, to } => {
            if names.len() < 2 {
                return Err(invalid("join needs at least two boundaries"));
            }
            let mut ids = Vec::new();
            for n in names {
                let b = find(section, n)?;
                if ids.contains(&b) {
                    return Err(invalid(format!("{n} is named twice")));
                }
                ids.push(b);
            }
            if !names.contains(to) {
                fresh(section, to)?;
            }
            let first = section.boundaries[ids[0]].clone();
            if let Some(other) = ids
                .iter()
                .map(|&b| &section.boundaries[b])
                .find(|b| b.role != first.role)
            {
                return Err(invalid(format!(
                    "{} and {} have different roles; give them one role first",
                    first.name, other.name
                )));
            }
            let mut edges: Vec<[usize; 2]> = ids
                .iter()
                .flat_map(|&b| section.boundaries[b].edges.clone())
                .collect();
            edges.sort_unstable();
            let moving = ids.iter().all(|&b| section.boundaries[b].moving);
            let at = ids.iter().copied().min().unwrap_or(0);
            let mut k = 0;
            section.boundaries.retain(|_| {
                k += 1;
                !ids.contains(&(k - 1))
            });
            section.boundaries.insert(
                at,
                Boundary {
                    name: to.clone(),
                    role: first.role,
                    moving,
                    edges,
                    why: None,
                },
            );
        }
        Change::Split { name } => {
            let b = find(section, name)?;
            let old = section.boundaries[b].clone();
            // the stretches: runs of edges that follow each other round a
            // loop
            let mut runs: Vec<Vec<[usize; 2]>> = Vec::new();
            for (l, lp) in section.loops.iter().enumerate() {
                let n = lp.len();
                let has: Vec<bool> = (0..n).map(|e| old.edges.contains(&[l, e])).collect();
                if has.iter().all(|&h| h) {
                    runs.push((0..n).map(|e| [l, e]).collect());
                    continue;
                }
                // start behind an edge that is not of the boundary
                let Some(start) = (0..n).find(|&e| !has[e]) else {
                    continue;
                };
                let mut run = Vec::new();
                for k in 1..=n {
                    let e = (start + k) % n;
                    if has[e] {
                        run.push([l, e]);
                    } else if !run.is_empty() {
                        runs.push(std::mem::take(&mut run));
                    }
                }
            }
            if runs.len() < 2 {
                return Err(invalid(format!(
                    "{name} is one connected stretch; pick gives single edges a name of their own"
                )));
            }
            // in the order of their first edge
            runs.sort_by_key(|r| r.iter().min().copied());
            let names: Vec<String> = (1..=runs.len()).map(|k| format!("{name}_{k}")).collect();
            for n in &names {
                fresh(section, n)?;
            }
            section.boundaries.remove(b);
            for (k, (run, n)) in runs.into_iter().zip(names).enumerate() {
                section.boundaries.insert(
                    b + k,
                    Boundary {
                        name: n,
                        role: old.role,
                        moving: old.moving,
                        edges: run,
                        why: None,
                    },
                );
            }
        }
        Change::Pick { at, to } => {
            let curves = section.curves()?;
            let mut best: Option<(f64, [usize; 2])> = None;
            for (l, lp) in curves.iter().enumerate() {
                for (e, c) in lp.iter().enumerate() {
                    let d = c.distance(*at);
                    if best.is_none_or(|(least, _)| d < least) {
                        best = Some((d, [l, e]));
                    }
                }
            }
            let Some((_, edge)) = best else {
                return Err(invalid("the section has no edges"));
            };
            let from = section
                .boundaries
                .iter()
                .position(|b| b.edges.contains(&edge))
                .ok_or_else(|| invalid("an edge of the section has no boundary"))?;
            let target = section.boundaries.iter().position(|b| b.name == *to);
            if target == Some(from) {
                return Ok(());
            }
            if target.is_none() {
                fresh(section, to)?;
            }
            let (role, moving) = (
                section.boundaries[from].role,
                section.boundaries[from].moving,
            );
            section.boundaries[from].edges.retain(|e| *e != edge);
            match target {
                Some(t) => {
                    section.boundaries[t].edges.push(edge);
                    section.boundaries[t].edges.sort_unstable();
                }
                None => section.boundaries.insert(
                    from + 1,
                    Boundary {
                        name: to.clone(),
                        role,
                        moving,
                        edges: vec![edge],
                        why: None,
                    },
                ),
            }
            section.boundaries.retain(|b| !b.edges.is_empty());
        }
    }
    Ok(())
}
