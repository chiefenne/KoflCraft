//! One surface mesh for all bodies of an assembly (MD-10, MD-21): the
//! joined faces of `mesh_step::assembly`, each meshed once on its exact
//! CAD face, so a face two bodies share carries the same triangles for
//! both, and the lines where three or more faces meet carry the same
//! points for all of them. The remesh is the wall remesh of a single body
//! ([`crate::remesh`], Botsch and Kobbelt 2004) with
//! [`RemeshOptions::complex`].
//!
//! Every triangle knows what lies behind it and in front of it (a solid
//! body, a closed space or the open surroundings), so the closed surface
//! of every body and of every space can be taken from the one mesh
//! ([`AssemblyWall::surface_of`]).

use std::collections::{BTreeMap, HashMap};

use mesh_core::geometry::Vec3;
use mesh_step::assembly::{Assembly, Side, Sides};
use mesh_step::tessellate::{TessOptions, tessellate};

use crate::exact_source::step_complex_of;
use crate::remesh::{ExactSource, RemeshOptions, RemeshStats, Stretch, remesh_exact};
use crate::sizing::SizeField;

/// The faces of an assembly with the same two sides: one wall of the
/// volume mesh (the outside of a body, the wall between a body and a
/// space, the contact of two bodies, a cap over an opening).
#[derive(Clone, Debug, PartialEq)]
pub struct WallClass {
    /// Behind the triangles (against their normal).
    pub behind: Side,
    /// In front of the triangles.
    pub front: Side,
    /// The surface body the faces belong to (a cap); `None` for the faces
    /// of solid bodies.
    pub cap: Option<usize>,
    /// The part of the wall the caller put the faces in (a boundary patch;
    /// 0 from [`assembly_wall`]).
    pub part: usize,
    /// The CAD faces (numbers of the joined model).
    pub faces: Vec<usize>,
    /// The area of the triangles.
    pub area: f64,
}

/// The surface mesh of an assembly.
#[derive(Clone, Debug)]
pub struct AssemblyWall {
    pub vertices: Vec<Vec3>,
    pub triangles: Vec<[usize; 3]>,
    /// The class of every triangle (index into `classes`).
    pub class: Vec<usize>,
    pub classes: Vec<WallClass>,
    /// The sides of every face of the joined model, its spaces and
    /// contacts.
    pub sides: Sides,
    pub stats: RemeshStats,
    /// The exact faces and the curves of the followed edges the mesh was
    /// projected onto.
    pub exact: std::sync::Arc<crate::exact_source::Exact>,
}

/// What a check of the mesh found (see [`AssemblyWall::check`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WallCheck {
    /// Edges with one triangle only.
    pub open_edges: usize,
    /// Edges with three or more triangles: the lines where sheets meet.
    pub shared_edges: usize,
    /// Triangles with the same three points as another.
    pub double_triangles: usize,
    /// Per body, then per space: edges of its own surface that are not
    /// used exactly once in each direction.
    pub unclosed: Vec<usize>,
    /// The volume inside the surface of every body.
    pub body_volume: Vec<f64>,
    /// The volume inside the surface of every space.
    pub space_volume: Vec<f64>,
}

fn sorted(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Mesh the joined faces of `assembly` with edges of about `opts.max_size`
/// (`tess`: the start mesh the remesh takes its connectivity from).
/// `opts.complex` is set here. Refused when the join left problems, a
/// body is not closed, or a face cannot be meshed.
pub fn assembly_wall(
    assembly: &Assembly,
    tess: &TessOptions,
    opts: RemeshOptions,
) -> Result<AssemblyWall, String> {
    assembly_wall_in_parts(assembly, tess, opts, &|_| 0, None)
}

/// [`assembly_wall`] with the faces split further by `part` (the boundary
/// patch of each CAD face: faces of one pair of sides in two parts are two
/// classes, and the line between them is followed), and with the sizes of
/// `field` where it asks for smaller triangles than `opts`.
pub fn assembly_wall_in_parts(
    assembly: &Assembly,
    tess: &TessOptions,
    opts: RemeshOptions,
    part: &dyn Fn(usize) -> usize,
    field: Option<&SizeField>,
) -> Result<AssemblyWall, String> {
    assembly_wall_of(assembly, tess, opts, part, field, &|side| side, &|_| {
        FaceAsk::default()
    })
}

/// What one CAD face asks of the surface mesh beyond the options that
/// hold for all.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FaceAsk {
    /// The measure of length of its triangles ([`Stretch`]).
    pub stretch: Option<Stretch>,
    /// A chord tolerance of its own, for a face that is to be meshed
    /// finer than `opts.tolerance` asks.
    pub tolerance: Option<f64>,
}

/// [`assembly_wall_in_parts`] with every side taken for what `taken`
/// says: a body that is left out for the surroundings
/// ([`Side::Outside`]), a body that is part of another (the filling of a
/// gap that is closed onto a part) for that other. A face with the same
/// on both sides is not meshed, and the classes of the faces are those of
/// the sides as taken, so that the wall of a part runs on over what is
/// added to it. The sides of the faces are found with all bodies in
/// place, so a body that is left out still bounds the spaces it touches.
/// `ask` is what single faces ask for; a class takes the measure of its
/// first face that has one and the smallest tolerance of its faces.
pub fn assembly_wall_of(
    assembly: &Assembly,
    tess: &TessOptions,
    opts: RemeshOptions,
    part: &dyn Fn(usize) -> usize,
    field: Option<&SizeField>,
    taken: &dyn Fn(Side) -> Side,
    ask: &dyn Fn(usize) -> FaceAsk,
) -> Result<AssemblyWall, String> {
    if let Some(problem) = assembly.problems.first() {
        return Err(format!("the bodies are not joined: {problem}"));
    }
    let brep = &assembly.brep;
    let clock = std::time::Instant::now();
    let trace = |what: &str| {
        if crate::trace_enabled() {
            eprintln!(
                "kofl trace: assembly wall: {what} at {:.2} s",
                clock.elapsed().as_secs_f64()
            );
        }
    };
    let first = tessellate(brep, &[], tess);
    if let Some((f, why)) = first.refused.first() {
        return Err(format!(
            "face {f} cannot be tessellated in its parameter plane: {why}"
        ));
    }
    let sides = assembly.sides(&first);
    if let Some(problem) = sides.problems.first() {
        return Err(format!("the sides of the faces are not clear: {problem}"));
    }
    // a class per pair of sides and part; a cap is a class of its own
    let mut index: BTreeMap<(Side, Side, Option<usize>, usize), usize> = BTreeMap::new();
    let mut classes: Vec<WallClass> = Vec::new();
    let mut class_of = vec![0usize; brep.faces.len()];
    let around = |f: usize| {
        (sides.of_face.get(f).copied())
            .unwrap_or([Side::Outside; 2])
            .map(taken)
    };
    for (f, face) in brep.faces.iter().enumerate() {
        let [behind, front] = around(f);
        let cap = brep
            .bodies
            .get(face.body)
            .is_some_and(|b| !b.solid)
            .then_some(face.body);
        let part = part(f);
        let c = *index.entry((behind, front, cap, part)).or_insert_with(|| {
            classes.push(WallClass {
                behind,
                front,
                cap,
                part,
                faces: Vec::new(),
                area: 0.0,
            });
            classes.len() - 1
        });
        classes[c].faces.push(f);
        class_of[f] = c;
    }
    trace("sides known");
    let chosen: Vec<usize> = (0..brep.faces.len())
        .filter(|&f| {
            let [behind, front] = around(f);
            behind != front
        })
        .collect();
    // all faces: the empty list, which is the same start mesh as before
    let chosen = if chosen.len() == brep.faces.len() {
        Vec::new()
    } else if chosen.is_empty() {
        return Err("none of the bodies is meshed".into());
    } else {
        chosen
    };
    let wall = step_complex_of(brep, &chosen, tess, opts.max_size, &|f| {
        class_of.get(f).copied().unwrap_or(0)
    })?;
    trace("start mesh and edges ready");
    let keep = vec![false; wall.triangles.len()];
    // the measure of a class: that of its first face that has one
    let stretched: HashMap<usize, Stretch> = (classes.iter().enumerate())
        .filter_map(|(c, class)| Some((c, class.faces.iter().find_map(|&f| ask(f).stretch)?)))
        .collect();
    let finer: HashMap<usize, f64> = (classes.iter().enumerate())
        .filter_map(|(c, class)| {
            let all = class.faces.iter().filter_map(|&f| ask(f).tolerance);
            Some((c, all.reduce(f64::min)?))
        })
        .collect();
    let source = ExactSource {
        surface: &wall.faces,
        lines: &wall.curves,
        relaxed: &wall.relaxed,
        stretch: (!stretched.is_empty()).then_some(&stretched),
        tolerance: (!finer.is_empty()).then_some(&finer),
    };
    let r = remesh_exact(
        &wall.vertices,
        &wall.triangles,
        &keep,
        &wall.group,
        RemeshOptions {
            complex: true,
            ..opts
        },
        field,
        &[],
        Some(&wall.features),
        &[],
        Some(source),
    )?;
    trace("remeshed");
    for (t, &c) in r.triangles.iter().zip(&r.group) {
        let [a, b, d] = t.map(|v| r.vertices[v]);
        if let Some(class) = classes.get_mut(c) {
            class.area += (b - a).cross(d - a).length() / 2.0;
        }
    }
    Ok(AssemblyWall {
        vertices: r.vertices,
        triangles: r.triangles,
        class: r.group,
        classes,
        sides,
        stats: r.stats,
        exact: std::sync::Arc::new(crate::exact_source::Exact {
            faces: wall.faces,
            curves: wall.curves,
        }),
    })
}

impl AssemblyWall {
    /// The closed surface round `side` (a body or a space), its normals
    /// pointing out of it: the triangles with `side` behind them as they
    /// are, those with `side` in front turned over. With each triangle its
    /// number in the whole mesh.
    pub fn surface_of(&self, side: Side) -> Vec<([usize; 3], usize)> {
        self.triangles
            .iter()
            .zip(&self.class)
            .enumerate()
            .filter_map(|(n, (t, &c))| {
                let class = self.classes.get(c)?;
                if class.behind == side {
                    Some((*t, n))
                } else if class.front == side {
                    Some(([t[0], t[2], t[1]], n))
                } else {
                    None
                }
            })
            .collect()
    }

    /// Count what would break a volume mesh: open edges, double
    /// triangles, and for every body and space whether its own surface is
    /// closed, with the volume inside it.
    pub fn check(&self) -> WallCheck {
        let mut uses: HashMap<(usize, usize), usize> = HashMap::new();
        let mut seen: HashMap<[usize; 3], usize> = HashMap::new();
        for t in &self.triangles {
            for k in 0..3 {
                *uses.entry(sorted(t[k], t[(k + 1) % 3])).or_default() += 1;
            }
            let mut s = *t;
            s.sort_unstable();
            *seen.entry(s).or_default() += 1;
        }
        let mut out = WallCheck {
            open_edges: uses.values().filter(|&&n| n < 2).count(),
            shared_edges: uses.values().filter(|&&n| n > 2).count(),
            double_triangles: seen.values().filter(|&&n| n > 1).count(),
            ..WallCheck::default()
        };
        let bodies = self.sides.body_volume.len();
        let rooms = (0..bodies)
            .map(Side::Body)
            .chain((0..self.sides.spaces.len()).map(Side::Space));
        for side in rooms {
            let surface = self.surface_of(side);
            // every edge once in each direction
            let mut directed: HashMap<(usize, usize), i64> = HashMap::new();
            let mut count: HashMap<(usize, usize), usize> = HashMap::new();
            let mut volume = 0.0;
            for (t, _) in &surface {
                for k in 0..3 {
                    let (a, b) = (t[k], t[(k + 1) % 3]);
                    *directed.entry(sorted(a, b)).or_default() += if a < b { 1 } else { -1 };
                    *count.entry(sorted(a, b)).or_default() += 1;
                }
                let [a, b, c] = t.map(|v| self.vertices[v]);
                volume += a.dot(b.cross(c)) / 6.0;
            }
            let bad = count
                .iter()
                .filter(|&(e, &n)| n != 2 || directed.get(e).copied().unwrap_or(0) != 0)
                .count();
            out.unclosed.push(bad);
            match side {
                Side::Body(_) => out.body_volume.push(volume),
                _ => out.space_volume.push(volume),
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mesh_step::assembly::assemble;
    use mesh_step::resolution::{Resolution, model_size};
    use mesh_step::step::read_step;

    /// Invariant (MD-14): a face that asks for a chord tolerance of its
    /// own ([`FaceAsk::tolerance`]) is meshed finer, and the faces of the
    /// other bodies keep their triangles. Of two pipes end to end, the
    /// faces of the first at a quarter of the tolerance get more than
    /// twice the triangles on its outside; the outside of the second,
    /// which meets the first at one ring only, grows by less than a
    /// third (beside that ring, from where the sizes grow). Breaks when
    /// the tolerance of a face does not reach its class, or reaches all
    /// classes. The remesh test has groups it numbers itself; this one
    /// holds the way from the faces of a body to the classes.
    #[test]
    fn the_faces_that_ask_are_meshed_finer_and_the_others_stay() {
        let path = format!(
            "{}/../../test-fixtures/step-assemblies/two_pipes.step",
            env!("CARGO_MANIFEST_DIR")
        );
        let model = read_step(&std::fs::read(path).unwrap()).unwrap();
        let joined = assemble(&model);
        let tess = Resolution::default()
            .options(model_size(&joined.brep))
            .unwrap();
        let opts = RemeshOptions {
            max_size: 4e-3,
            min_size: 5e-4,
            tolerance: 2e-4,
            complex: true,
            ..RemeshOptions::default()
        };
        let body = |name: &str| {
            (joined.brep.bodies.iter())
                .position(|b| b.name == name)
                .unwrap()
        };
        let (a, b) = (body("pipe_a"), body("pipe_b"));
        let run = |own: Option<f64>| {
            assembly_wall_of(&joined, &tess, opts, &|_| 0, None, &|side| side, &|f| {
                FaceAsk {
                    stretch: None,
                    tolerance: own.filter(|_| joined.brep.faces[f].body == a),
                }
            })
            .unwrap()
        };
        // the triangles between a body and the surroundings
        let outside = |wall: &AssemblyWall, body: usize| {
            (wall.class.iter())
                .filter(|&&c| {
                    let class = &wall.classes[c];
                    let sides = [class.behind, class.front];
                    sides.contains(&Side::Body(body)) && sides.contains(&Side::Outside)
                })
                .count()
        };
        let (free, fine) = (run(None), run(Some(5e-5)));
        let check = fine.check();
        assert_eq!((check.open_edges, check.double_triangles), (0, 0));
        let (was, now) = (outside(&free, a), outside(&fine, a));
        assert!(
            now > 2 * was,
            "the pipe that asks: {was} triangles, then {now}"
        );
        let (was, now) = (outside(&free, b), outside(&fine, b));
        assert!(
            3 * now < 4 * was,
            "the other pipe: {was} triangles, then {now}"
        );
    }
}
