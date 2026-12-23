//! The flow space of whole CAD files: the seven parts of
//! `test-fixtures/flow-parts`, whose fluid volumes the CAD kernel gave, and
//! the housing of the heat exchanger.

use mesh_flow::{
    FlowFile, FlowSpace, Marked, Opening, Openings, Part, Rank, Refusal, Role, Source, SourceFile,
    Vec3, propose,
};
use mesh_step::resolution::{Resolution, model_size};
use mesh_step::step::{StepBrep, read_step};
use mesh_step::tessellate::{TessOptions, tessellate};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("../../test-fixtures/{name}")).unwrap()
}

fn part(name: &str) -> Part {
    let model = read_step(&fixture(&format!("flow-parts/{name}.step"))).unwrap();
    Part::new(&model, None).unwrap()
}

fn proposed(part: &Part) -> (Openings, Vec<Opening>, Vec<usize>) {
    let found = part.openings();
    let (marked, inside) = propose(part, &found);
    (
        found,
        marked.into_iter().map(|m| m.opening).collect(),
        inside,
    )
}

/// The volume inside every body (mm³), after a check that its triangles
/// close and look outwards. Two cuts, the second at half the angle, give
/// the limit: the error of a polygon falls with the square of its angle.
fn volumes(brep: &StepBrep) -> Vec<f64> {
    let normal = Resolution::default().options(model_size(brep)).unwrap();
    let at = |angle: f64| {
        let options = TessOptions {
            angle_deg: angle,
            chord: normal.chord * (angle / normal.angle_deg).powi(2),
            ..normal
        };
        let t = tessellate(brep, &[], &options);
        assert_eq!(t.refused, [], "every face has triangles");
        assert_eq!(t.open_edges(), Vec::<[usize; 2]>::new(), "closed");
        let mut volume = vec![0.0; brep.bodies.len()];
        for (tri, &f) in t.triangles.iter().zip(&t.face_of) {
            let [a, b, c] = tri.map(|i| t.points[i]);
            volume[brep.faces[f].body] += a.dot(b.cross(c)) / 6.0 * 1e9;
        }
        volume
    };
    let (coarse, fine) = (at(7.5), at(3.75));
    coarse
        .iter()
        .zip(&fine)
        .map(|(a, b)| b + (b - a) / 3.0)
        .collect()
}

fn cad_faces(space: &FlowSpace) -> usize {
    space
        .source
        .iter()
        .filter(|s| matches!(s, Source::Cad(_)))
        .count()
}

/// Fluid volumes of the CAD kernel (mm³, printed by `make.py`) and the
/// number of ends the fluid has.
const PARTS: [(&str, &[f64], usize); 7] = [
    ("flanged_elbow", &[23509.119986], 2),
    ("valve_body", &[13664.830728], 3),
    ("slot_manifold", &[45710.123257], 4),
    ("side_port", &[25229.900196], 2),
    ("funnel", &[16493.361431], 2),
    ("ring_duct", &[34530.663690], 2),
    ("two_channels", &[4712.388980, 3015.928947], 4),
];

// Keep rule (FS-10, FS-13). Invariant: what the program proposes for a part
// closes to the fluid the CAD kernel cut out of it, to 0.002 % (0.5 % for the
// port in a curved wall, whose cap is a surface of its own), with as many
// open ends as the part has: bolt holes and screw holes stay out. Breaks
// when an opening is taken from the wrong side of its rim, a wall of the
// solid's outside comes along, a cap does not meet its edges, or a drilled
// hole counts as an end. The mesher's tests see a wrong space only as a mesh
// that is a little too large.
#[test]
fn what_is_proposed_closes_to_the_fluid_of_the_cad_kernel() {
    for (name, fluid, ends) in PARTS {
        let part = part(name);
        let (found, openings, _) = proposed(&part);
        let likely = found.all.iter().filter(|f| f.rank == Rank::Likely);
        assert_eq!(likely.count(), ends, "{name}: {found:#?}");
        assert_eq!(openings.len(), ends, "{name}");
        let space = part.flow_space(&openings, &[]).unwrap();
        let limit = if name == "side_port" { 5e-3 } else { 2e-5 };
        let volumes = volumes(&space.brep);
        assert_eq!(volumes.len(), fluid.len(), "{name}");
        for (v, f) in volumes.iter().zip(fluid) {
            assert!((v / f - 1.0).abs() < limit, "{name}: {v} vs {f}");
        }
    }
}

// Keep rule (FS-12). Invariant: a duct adds its rim's area times its length
// in front of every opening, also of a ring and an oval, and ends flat in a
// plane; the CAD faces stay the same. Breaks when a duct starts at the cap
// instead of the rim, or its end is copied from a curved mouth. Without it
// only the closed shell would be checked, and a duct into the part closes
// too.
#[test]
fn a_duct_adds_its_length_and_ends_flat() {
    let length = 0.012;
    for (name, fluid, _) in PARTS {
        let part = part(name);
        let (_, mut openings, _) = proposed(&part);
        let plain = cad_faces(&part.flow_space(&openings, &[]).unwrap());
        for o in &mut openings {
            o.extend = length;
        }
        let space = part.flow_space(&openings, &[]).unwrap();
        assert_eq!(cad_faces(&space), plain, "{name}");
        // a mouth that is not plane is levelled first, by its unevenness
        let ducts: f64 = space
            .rims
            .iter()
            .map(|r| r.area * (r.uneven + length) * 1e9)
            .sum();
        let volume: f64 = volumes(&space.brep).iter().sum();
        let want = fluid.iter().sum::<f64>() + ducts;
        let limit = if name == "side_port" { 5e-3 } else { 5e-4 };
        assert!(
            (volume / want - 1.0).abs() < limit,
            "{name}: {volume} vs {want}"
        );
        for (f, s) in space.brep.faces.iter().zip(&space.source) {
            if matches!(s, Source::Cap(_)) {
                assert!(
                    matches!(f.surface, mesh_step::cad::CadSurface::Plane { .. }),
                    "{name}: the end of a duct is flat"
                );
            }
        }
    }
}

// Keep rule (FS-09, FS-11). Invariant: the housing of the maintainer's heat
// exchanger, a file of a CAD program with other parts in it, has exactly
// its four nozzles as ends (two of 40 mm, two of 30 mm); its flow space has
// 11 of the 30 CAD faces and 3.109 litres, and with the file that closes
// the nozzles by named surfaces the openings take those names. Breaks when
// one of a nozzle's two circles (bore and outside) is taken for the other,
// or a part name picks the wrong solid. The made parts have neither parts
// beside them nor names.
#[test]
fn the_heat_exchanger_housing_has_its_four_nozzles() {
    let open = read_step(&fixture("heat-exchanger/SHELL_TUBE_HX.step")).unwrap();
    let error = Part::new(&open, None).err().unwrap();
    assert!(error.contains("housing"), "names the parts: {error}");
    let part = Part::new(&open, Some("housing")).unwrap();
    let (found, openings, _) = proposed(&part);
    let mut wide: Vec<f64> = found
        .all
        .iter()
        .filter(|f| f.rank == Rank::Likely)
        .map(|f| (f.rim.diameter() * 1e3 * 10.0).round() / 10.0)
        .collect();
    wide.sort_by(f64::total_cmp);
    assert_eq!(wide, [30.0, 30.0, 40.0, 40.0]);
    let space = part.flow_space(&openings, &[]).unwrap();
    assert_eq!((part.faces().len(), cad_faces(&space)), (30, 11));
    let volume = volumes(&space.brep)[0];
    // Open CASCADE, run once: a box less the housing and a plug in every
    // nozzle leaves 3,109,683 mm³ inside
    assert!((volume / 3_109_683.0 - 1.0).abs() < 1e-4, "{volume}");

    let closed = fixture("heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step");
    let part = Part::new(&read_step(&closed).unwrap(), Some("housing")).unwrap();
    let (_, openings, _) = proposed(&part);
    let mut names: Vec<(&str, Role)> = openings.iter().map(|o| (o.name.as_str(), o.role)).collect();
    names.sort_unstable_by_key(|n| n.0);
    assert_eq!(
        names,
        [
            ("air_inlet", Role::Inlet),
            ("air_outlet", Role::Outlet),
            ("water_inlet", Role::Inlet),
            ("water_outlet", Role::Outlet),
        ]
    );
}

// Keep rule (FS-10, card 7). Invariant: one CAD edge of a mouth marks the
// whole mouth, and so does the end face round it, whichever is clicked: a
// circle, a hole in a curved wall, eight edges of a slot, a ring of two
// loops. Breaks when the walk round the rim stops at a corner or takes the
// other circle of the end face. The automatic openings do not go this way.
#[test]
fn one_edge_or_the_end_face_marks_the_whole_opening() {
    for (name, _, _) in PARTS {
        let part = part(name);
        let found = part.openings();
        for f in found.all.iter().filter(|f| f.rank == Rank::Likely) {
            let edges = f.rim.edges();
            for &e in &edges {
                let rim = part.rim_at_edge(e).unwrap();
                assert_eq!(rim.edges(), edges, "{name}, edge {e}");
                assert!(rim.out.dot(f.rim.out) > 0.99, "{name}, edge {e}");
            }
            if let Some(face) = f.face {
                let rim = part.rim_at_face(face, Some(f.rim.centre)).unwrap();
                assert_eq!(rim.edges(), edges, "{name}, face {face}");
            }
        }
    }
}

// Keep rule (FS-14, card 9). Invariant: a hole nobody marked is a refusal
// that names that hole, where it is and the CAD faces the way out goes
// over, never a space with the part's outside in it; marked as a wall it
// closes the space without an opening there. Breaks when the walk from the
// openings runs round the rim to the outside without noticing.
#[test]
fn a_forgotten_opening_is_shown() {
    let part = part("valve_body");
    let (_, mut openings, _) = proposed(&part);
    // the stepped branch, up
    let branch = openings
        .iter()
        .position(|o| o.out.is_some_and(|d| d.z > 0.9))
        .unwrap();
    let forgotten = openings.remove(branch);
    let Err(Refusal::Leak(leak)) = part.flow_space(&openings, &[]) else {
        panic!("a leak");
    };
    assert_eq!(leak.holes.len(), 1, "{leak:?}");
    assert_eq!(leak.holes[0].edges(), forgotten.edges);
    assert!((leak.holes[0].centre - Vec3::new(0.03, 0.02, 0.04)).length() < 1e-6);
    assert!(leak.path.len() >= 2, "{leak:?}");
    let words = Refusal::Leak(leak).to_string();
    assert!(words.contains("16 mm") && words.contains("wall"), "{words}");
    openings.push(Opening {
        role: Role::Wall,
        ..forgotten
    });
    assert_eq!(
        part.flow_space(&openings, &[]).unwrap().brep.bodies.len(),
        1
    );
}

// Keep rule (FS-10, FS-16). Invariant: of a part with two passages the
// face inside one keeps to that one, and the choices written to the file
// and read back make the same space, face for face, with the names and
// roles; a file whose STEP changed, a name used twice or a word that is no
// key is refused with the place. Breaks when the file loses a digit, an
// edge or the face inside. The tools read the file through the same code
// and would not notice a loss.
#[test]
fn the_choices_survive_the_file() {
    let bytes = fixture("flow-parts/two_channels.step");
    let model = read_step(&bytes).unwrap();
    let part = Part::new(&model, None).unwrap();
    let found = part.openings();
    let (openings, inside) = propose(&part, &found);
    assert_eq!((openings.len(), inside.len()), (4, 1));
    let mut file = FlowFile {
        source: SourceFile::of("two_channels.step", &bytes, part.name()),
        resolution: Resolution::default(),
        inside,
        openings,
        walls: Vec::new(),
    };
    let first: Vec<usize> = (0..4)
        .filter(|&i| found.all[i].space == found.all[0].space)
        .collect();
    file.openings[first[0]].opening.name = "cold_in".into();
    file.openings[first[0]].opening.extend = 0.0125;
    let space = file.domain(&model).unwrap();
    assert_eq!(space.space.brep.bodies.len(), 1, "one of the two passages");
    let text = file.write();
    let again = FlowFile::read(&text).unwrap();
    assert_eq!(again.write(), text);
    again.source.check(&bytes).unwrap();
    let back = again.domain(&model).unwrap();
    assert_eq!(back.space.source, space.space.source);
    assert_eq!(back.patch_of, space.patch_of);
    let names: Vec<&str> = back.patches.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["cold_in", "outlet", "cold_in_duct", "wall"]);
    assert!((volumes(&back.space.brep)[0] / volumes(&space.space.brep)[0] - 1.0).abs() < 1e-9);

    let mut changed = bytes.clone();
    changed.push(b'\n');
    let e = again.source.check(&changed).unwrap_err();
    assert!(e.contains("two_channels.step"), "{e}");
    let e = FlowFile::read(&text.replace("extend_mm", "extend")).unwrap_err();
    assert!(e.contains("extend"), "{e}");
    let mut twice = again;
    let same: Marked = twice.openings[first[0]].clone();
    twice.openings[first[1]].opening.name = same.opening.name;
    let e = twice.domain(&model).unwrap_err().to_string();
    assert!(e.contains("cold_in"), "{e}");
}
