//! Several solid parts as one: joined where they touch
//! ([`mesh_step::assembly`]), with the faces between two of them left out,
//! so that what is left is the surface the fluid and the surroundings see
//! (FS-15). The search for openings and spaces then works on it as on a
//! single part.

use std::collections::BTreeMap;

use mesh_step::assembly::assemble;
use mesh_step::step::{StepBody, StepBrep, StepEdge, StepFace};

use crate::cap::across;
use crate::gaps::run_into;
use crate::part::HashMap;

/// Where a face of the joined parts comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Origin {
    /// This CAD face of the file.
    Cad(usize),
    /// The end of the filling of this gap.
    Gap(usize),
}

/// Parts of a model ready for the search: one of them as the file has it,
/// or several joined to one solid.
pub(crate) struct United {
    pub brep: StepBrep,
    /// The solid in `brep`.
    pub body: usize,
    /// Where every face of `brep` comes from.
    pub origin: Vec<Origin>,
    /// The CAD edge of the file every edge of `brep` is a piece of; `None`
    /// for one that a filled gap makes.
    pub edge_of: Vec<Option<usize>>,
    /// The edges of `brep` that lie on every CAD edge of the file.
    pub pieces: HashMap<usize, Vec<usize>>,
}

/// The bodies `bodies` of `model` alone, with the numbers their faces and
/// edges have in `model`.
pub(crate) fn extract(model: &StepBrep, bodies: &[usize]) -> (StepBrep, Vec<usize>, Vec<usize>) {
    let mut out = StepBrep {
        unit: model.unit.clone(),
        to_metre: model.to_metre,
        precision: model.precision,
        system: model.system.clone(),
        ..StepBrep::default()
    };
    let mut faces = Vec::new();
    let mut edges = Vec::new();
    let mut edge: BTreeMap<usize, usize> = BTreeMap::new();
    for &b in bodies {
        let body = &model.bodies[b];
        let number = out.bodies.len();
        let mut face: BTreeMap<usize, usize> = BTreeMap::new();
        for &f in &body.faces {
            let mut new = StepFace {
                body: number,
                ..model.faces[f].clone()
            };
            let mut at = |e: &mut usize| {
                let old = *e;
                *e = *edge.entry(old).or_insert_with(|| {
                    out.edges.push(StepEdge {
                        faces: Vec::new(),
                        ..model.edges[old].clone()
                    });
                    edges.push(old);
                    out.edges.len() - 1
                });
            };
            new.edges.iter_mut().for_each(&mut at);
            new.loops.iter_mut().flatten().for_each(|r| at(&mut r.0));
            let k = out.faces.len();
            for &e in &new.edges {
                if !out.edges[e].faces.contains(&k) {
                    out.edges[e].faces.push(k);
                }
            }
            face.insert(f, k);
            faces.push(f);
            out.faces.push(new);
        }
        let of = |list: &[usize]| list.iter().filter_map(|f| face.get(f).copied()).collect();
        out.bodies.push(StepBody {
            faces: of(&body.faces),
            shells: body.shells.iter().map(|s| of(s)).collect(),
            ..body.clone()
        });
    }
    (out, faces, edges)
}

/// Add the bodies of `from` to `to`; the numbers its faces and edges start
/// at there.
pub(crate) fn append(to: &mut StepBrep, from: &StepBrep) -> (usize, usize) {
    let (bodies, faces, edges) = (to.bodies.len(), to.faces.len(), to.edges.len());
    let moved = |list: &[usize]| list.iter().map(|f| f + faces).collect::<Vec<_>>();
    to.edges.extend(from.edges.iter().map(|e| StepEdge {
        faces: moved(&e.faces),
        ..e.clone()
    }));
    to.faces.extend(from.faces.iter().map(|f| {
        StepFace {
            body: f.body + bodies,
            edges: f.edges.iter().map(|e| e + edges).collect(),
            loops: (f.loops.iter())
                .map(|l| l.iter().map(|&(e, fw)| (e + edges, fw)).collect())
                .collect(),
            ..f.clone()
        }
    }));
    to.bodies.extend(from.bodies.iter().map(|b| StepBody {
        faces: moved(&b.faces),
        shells: b.shells.iter().map(|s| moved(s)).collect(),
        ..b.clone()
    }));
    (faces, edges)
}

impl United {
    /// The solids `parts` of `model` and the fillings `fills` of the gaps
    /// between them as one solid called `name`, with the surface bodies of
    /// the model (caps it has) beside it.
    pub fn of(
        model: &StepBrep,
        parts: &[usize],
        fills: &[(usize, StepBrep)],
        name: &str,
    ) -> Result<Self, String> {
        let (mut all, faces, edges) = extract(model, parts);
        let mut origin: Vec<Origin> = faces.into_iter().map(Origin::Cad).collect();
        let known = edges.len();
        for (k, fill) in fills {
            append(&mut all, fill);
            origin.resize(all.faces.len(), Origin::Gap(*k));
        }
        let joined = assemble(&all);
        if let Some(why) = run_into(&all, &joined) {
            return Err(why);
        }
        if let Some(p) = joined.problems.first() {
            return Err(format!(
                "the parts cannot be joined where they touch: {p}{}",
                match joined.problems.len() {
                    1 => String::new(),
                    n => format!(" (and {} more)", n - 1),
                }
            ));
        }
        let whole = joined.brep;
        let mut out = StepBrep {
            unit: whole.unit.clone(),
            to_metre: whole.to_metre,
            precision: whole.precision,
            system: whole.system.clone(),
            edges: (whole.edges.iter())
                .map(|e| StepEdge {
                    faces: Vec::new(),
                    ..e.clone()
                })
                .collect(),
            ..StepBrep::default()
        };
        let mut edge_of: Vec<Option<usize>> = (joined.edge_source.iter())
            .map(|s| s.first().filter(|&&e| e < known).map(|&e| edges[e]))
            .collect();
        let mut pieces: HashMap<usize, Vec<usize>> = HashMap::default();
        for (p, s) in joined.edge_source.iter().enumerate() {
            for &e in s.iter().filter(|&&e| e < known) {
                pieces.entry(edges[e]).or_default().push(p);
            }
        }
        // a face with a part on either side is gone
        let mut from = Vec::new();
        for (f, face) in whole.faces.iter().enumerate() {
            if joined.front[f].is_some() {
                continue;
            }
            let number = out.faces.len();
            for &e in &face.edges {
                out.edges[e].faces.push(number);
            }
            out.faces.push(StepFace {
                body: 0,
                ..face.clone()
            });
            from.push(origin[joined.source[f][0]]);
        }
        for (e, copy) in part_edges(&mut out) {
            edge_of.push(edge_of[e]);
            if let Some(cad) = edge_of[e] {
                pieces.entry(cad).or_default().push(copy);
            }
        }
        let all: Vec<usize> = (0..out.faces.len()).collect();
        out.bodies.push(StepBody {
            name: name.into(),
            part: name.into(),
            solid: true,
            shells: vec![all.clone()],
            faces: all,
            color: None,
            material: None,
            hidden: false,
        });
        let sheets: Vec<usize> = (0..model.bodies.len())
            .filter(|&b| !model.bodies[b].solid)
            .collect();
        let (caps, faces, edges) = extract(model, &sheets);
        let (_, first) = append(&mut out, &caps);
        from.extend(faces.into_iter().map(Origin::Cad));
        for (k, e) in edges.into_iter().enumerate() {
            edge_of.push(Some(e));
            pieces.entry(e).or_default().push(first + k);
        }
        Ok(Self {
            brep: out,
            body: 0,
            origin: from,
            edge_of,
            pieces,
        })
    }
}

/// Two parts that touch only along an edge have four faces there. The
/// faces on either side of a void keep together: every pair gets an edge of
/// its own, so that nothing flows along the line from the one void into the
/// other. The edge copied and its copy, in the order of the new numbers.
fn part_edges(brep: &mut StepBrep) -> Vec<(usize, usize)> {
    let mut uses: Vec<Vec<(usize, bool)>> = vec![Vec::new(); brep.edges.len()];
    for (f, face) in brep.faces.iter().enumerate() {
        for &(e, fw) in face.loops.iter().flatten() {
            uses[e].push((f, fw));
        }
    }
    let mut copies = Vec::new();
    for (e, on) in uses.iter().enumerate().filter(|(_, u)| u.len() > 2) {
        let c = &brep.edges[e].curve;
        let (a, b) = c.domain();
        let (p, along, _) = c.eval(a + 0.47 * (b - a));
        // the direction into every face, as an angle about the edge
        let x = across(along * (1.0 / along.length().max(f64::MIN_POSITIVE)));
        let (u, w) = (along.cross(x), along.cross(along.cross(x)) / along.length());
        let mut round: Vec<(f64, usize, bool)> = (on.iter())
            .filter_map(|&(f, fw)| {
                let face = &brep.faces[f];
                let n = face.surface.closest(p)?.1;
                let n = if face.same_sense { n } else { n * -1.0 };
                let into = n.cross(if fw { along } else { along * -1.0 });
                Some((into.dot(w).atan2(into.dot(u)), f, fw))
            })
            .collect();
        round.sort_by(|x, y| x.0.total_cmp(&y.0));
        // a face that runs the edge forward has the void on the side of
        // growing angles, up to the next face
        let n = round.len();
        let pairs: Vec<[usize; 2]> = (0..n)
            .filter(|&k| round[k].2 && !round[(k + 1) % n].2)
            .map(|k| [round[k].1, round[(k + 1) % n].1])
            .collect();
        if 2 * pairs.len() != on.len() {
            continue;
        }
        for pair in &pairs[1..] {
            let copy = brep.edges.len();
            let mut edge = brep.edges[e].clone();
            edge.faces = pair.to_vec();
            brep.edges.push(edge);
            brep.edges[e].faces.retain(|f| !pair.contains(f));
            for &f in pair {
                let face = &mut brep.faces[f];
                for r in face.loops.iter_mut().flatten().filter(|r| r.0 == e) {
                    r.0 = copy;
                }
                for x in face.edges.iter_mut().filter(|x| **x == e) {
                    *x = copy;
                }
            }
            copies.push((e, copy));
        }
    }
    copies
}
