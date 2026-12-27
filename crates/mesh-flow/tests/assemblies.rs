//! The flow spaces between several solid parts: the maintainer's heat
//! exchanger, the assemblies of `test-fixtures/flow-assemblies`, whose fluid
//! volumes the CAD kernel gave, and parts made of blocks.

use mesh_flow::file::SUFFIX;
use mesh_flow::{
    Domain, FlowFile, Fluid, Gap, GapChoice, GapState, Kind, Mesher, Opening, Part, Rank, Refusal,
    Role, SourceFile, Vec3, gaps, propose, solid_parts,
};
use mesh_step::measure::measures;
use mesh_step::resolution::{Resolution, model_size};
use mesh_step::solids::block;
use mesh_step::step::{StepBrep, read_step};
use mesh_step::tessellate::tessellate;

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("../../test-fixtures/{name}.step")).unwrap()
}

fn model(name: &str) -> StepBrep {
    read_step(&fixture(name)).unwrap()
}

/// What the program proposes for the parts as they are.
fn proposed(part: &Part) -> FlowFile {
    let (openings, inside) = propose(part, &part.openings());
    FlowFile {
        source: SourceFile {
            parts: part.names().to_vec(),
            ..SourceFile::default()
        },
        inside,
        openings,
        wall_per_part: true,
        ..FlowFile::default()
    }
}

/// The volume of every space by name (mm³), after a check that its
/// triangles close.
fn volumes(d: &Domain) -> Vec<(String, f64)> {
    let brep = &d.space.brep;
    let options = Resolution::default().options(model_size(brep)).unwrap();
    let t = tessellate(brep, &[], &options);
    assert_eq!(t.refused, [], "every face has triangles");
    assert_eq!(t.open_edges(), Vec::<[usize; 2]>::new(), "closed");
    let of = |b: &mesh_step::step::StepBody| measures(brep, &b.faces).unwrap().volume * 1e9;
    let mut out: Vec<(String, f64)> = brep
        .bodies
        .iter()
        .map(|b| (b.name.clone(), of(b)))
        .collect();
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

fn near(got: f64, want: f64, limit: f64, what: &str) {
    assert!((got / want - 1.0).abs() < limit, "{what}: {got} vs {want}");
}

// Keep rule (FS-15; the check of stage 3). Invariant: the heat exchanger as
// a whole has two fluids that do not meet, the air round the seven tubes
// with the volume Gmsh gives (1,166,661 mm³) and the water in them, and with
// the housing's inside less the parts in it as their sum; the file with the
// CAD caps gives the same as the one without, and names them after its caps.
// Breaks when a contact of a tube with a sheet or a baffle is not cut, a
// piece of a cut face goes to the wrong side, or a cap of the file counts as
// a wall. The parts of the other tests touch in one place each.
#[test]
fn the_heat_exchanger_has_an_air_side_and_a_water_side() {
    let mut all = Vec::new();
    for (name, spaces) in [
        ("SHELL_TUBE_HX", ["fluid_1", "fluid_2"]),
        ("SHELL_TUBE_HX_closed_fluid_domains", ["water", "air"]),
    ] {
        let model = model(&format!("heat-exchanger/{name}"));
        let part = Part::new(&model, &[]).unwrap();
        assert_eq!(part.names().len(), 13);
        let file = proposed(&part);
        let d = file.domain_of(&part).unwrap();
        let named: Vec<&str> = (d.space.brep.bodies.iter())
            .map(|b| b.name.as_str())
            .collect();
        assert_eq!(named, spaces);
        assert_eq!(d.patches.len(), 4 + 13, "ports and a wall per part");
        assert!(d.patches.iter().any(|p| p.name == "tube_center_wall"));
        // the volumes on the triangles of the search
        let found = part.openings().spaces;
        all.push((found.iter().map(|v| v.volume).collect::<Vec<_>>(), d));
        // one of the two by its name
        let one = FlowFile {
            keep: vec![spaces[1].into()],
            ..file
        };
        let d = one.domain_of(&part).unwrap();
        assert_eq!(d.space.brep.bodies.len(), 1);
        let inlets = d.patches.iter().filter(|p| p.role == Role::Inlet);
        assert_eq!(inlets.count(), 1);
    }
    for (a, b) in all[0].0.iter().zip(&all[1].0) {
        near(*a, *b, 1e-9, "with and without caps");
    }
    let v = volumes(&all[1].1);
    assert_eq!((v[0].0.as_str(), v[1].0.as_str()), ("air", "water"));
    near(v[0].1, 1_166_661.0, 5e-5, "air");
    // the inside of the housing (Open CASCADE), less its 12 parts
    near(v[0].1 + v[1].1 + 458_971.8, 3_109_683.0, 1e-4, "both");
}

/// The pipe in the tank: its gaps in the order pipe_left in its wall,
/// pipe_right in its wall, one half against the other.
fn loose_pipe(states: [GapState; 3]) -> (StepBrep, Vec<Gap>) {
    let model = model("flow-assemblies/loose_pipe");
    let mut found = gaps(&model, &[], None).unwrap();
    let between = |a: &str, b: &str| {
        let hit = found
            .iter()
            .position(|g| g.parts == [a.to_string(), b.to_string()]);
        hit.unwrap_or_else(|| panic!("{a} and {b}: {found:?}"))
    };
    let order = [
        between("tank", "pipe_left"),
        between("tank", "pipe_right"),
        between("pipe_left", "pipe_right"),
    ];
    assert_eq!(found.len(), 3, "and no other");
    for (k, s) in order.into_iter().zip(states) {
        found[k].state = s;
    }
    let found = order.map(|k| found[k].clone()).to_vec();
    (model, found)
}

/// Shell and tube of the pipe in the tank, their openings named.
fn shell_and_tube(part: &Part, walls: bool) -> FlowFile {
    let at = |name: &str, role: Role, space: &str, centre: [f64; 3], near: f64| {
        let c = Vec3::new(centre[0], centre[1], centre[2]) * 1e-3;
        let found = part.openings();
        let rim = (found.all.iter().map(|f| f.rim.clone()))
            .filter(|r| (r.centre - c).length() < 1e-4)
            .min_by(|a, b| {
                let off = |d: f64| (d - near * 1e-3).abs();
                off(a.diameter()).total_cmp(&off(b.diameter()))
            })
            .unwrap_or_else(|| panic!("{name}: {found:?}"));
        let o = Opening {
            space: space.into(),
            ..Opening::new(name, role, Vec::new())
        };
        mesh_flow::Marked::new(o, &rim, "")
    };
    let mut openings = vec![
        at("shell_in", Role::Inlet, "shell", [15.0, 20.0, 40.0], 8.0),
        at("shell_out", Role::Outlet, "shell", [65.0, 20.0, 40.0], 8.0),
        at("tube_in", Role::Inlet, "tube", [0.0, 20.0, 20.0], 8.0),
        at("tube_out", Role::Outlet, "tube", [80.0, 20.0, 20.0], 8.0),
    ];
    if walls {
        // the play round the pipe ends in a ring at either end
        openings.push(at("slit_1", Role::Wall, "shell", [0.0, 20.0, 20.0], 2.0));
        openings.push(at("slit_2", Role::Wall, "shell", [80.0, 20.0, 20.0], 2.0));
    }
    FlowFile {
        source: SourceFile {
            parts: part.names().to_vec(),
            ..SourceFile::default()
        },
        openings,
        ..FlowFile::default()
    }
}

/// The CAD kernel's volumes of the two (mm³, printed by `make.py`).
const SHELL: f64 = 57604.867681;
const TUBE: f64 = 4021.238597;

// Keep rule (FS-15, card 9; MD-10). Invariant: the play of 0.1 mm round a
// pipe and between its halves is found, once each, with its width, its area
// and its CAD faces. Closed, or not answered yet, the two fluids are apart
// with the CAD kernel's volumes, the part floating in the one taken off it.
// Breaks when a filling does not meet the walls it lies between, a gap is
// found twice (from either side), or a floating part is forgotten.
#[test]
fn gaps_are_found_and_closing_them_parts_the_fluids() {
    use GapState::{Ask, Close};
    let round = std::f64::consts::TAU;
    for states in [[Close; 3], [Ask; 3]] {
        let (model, found) = loose_pipe(states);
        for g in &found {
            near(g.width[0], 1e-4, 1e-3, "narrowest");
            near(g.width[1], 1e-4, 1e-3, "widest");
            assert_eq!(g.open_for_good(), None);
        }
        near(
            found[0].area,
            round * 5.05e-3 * 5e-3,
            1e-2,
            "round the pipe",
        );
        near(found[2].area, round * 4.5e-3 * 1e-3, 1e-2, "the pipe's end");
        let part = Part::with_gaps(&model, &[], found).unwrap();
        let d = shell_and_tube(&part, false).domain_of(&part).unwrap();
        let v = volumes(&d);
        assert_eq!((v[0].0.as_str(), v[1].0.as_str()), ("shell", "tube"));
        near(v[0].1, SHELL, 1e-5, "shell");
        near(v[1].1, TUBE, 5e-5, "tube");
        assert_eq!(d.space.brep.bodies[0].shells.len(), 2, "the floating block");
        let open = if states[0] == Ask { 3 } else { 0 };
        assert_eq!(d.undecided(&part).len(), open);
    }
}

// Keep rule (FS-15). Invariant: a gap that is kept has the fluid in it: with
// the play round the pipe kept and its ends marked, the shell side is larger
// by just that play; not marked, the refusal names the gap one gets out
// through; and with the slit between the halves kept, the two fluids meet
// and the refusal names that gap. Breaks when a kept gap is filled all the
// same, or a leak through one is told as a hole somewhere else.
#[test]
fn a_kept_gap_lets_the_fluid_in() {
    use GapState::{Close, Keep};
    let (model, found) = loose_pipe([Keep, Keep, Close]);
    let part = Part::with_gaps(&model, &[], found).unwrap();
    let d = shell_and_tube(&part, true).domain_of(&part).unwrap();
    let play = 2.0 * 5.0 * std::f64::consts::PI * (5.1f64.powi(2) - 5.0f64.powi(2));
    near(volumes(&d)[0].1, SHELL + play, 1e-5, "with the play");
    assert_eq!(d.gaps, [0, 1, 2], "all three bear on the two");
    let Err(Refusal::Leak(leak)) = shell_and_tube(&part, false).domain_of(&part) else {
        panic!("open round the pipe");
    };
    assert!(leak.gap.is_some_and(|g| g < 2), "{leak:?}");

    let (model, found) = loose_pipe([Close, Close, Keep]);
    let part = Part::with_gaps(&model, &[], found).unwrap();
    let e = shell_and_tube(&part, false).domain_of(&part).unwrap_err();
    let words = e.to_string();
    let Refusal::Mixed(m) = e else {
        panic!("the two fluids meet: {words}");
    };
    assert_eq!((m.gap, m.names), (Some(2), ["shell".into(), "tube".into()]));
    assert!(words.contains("pipe_left and pipe_right"), "{words}");
}

// Keep rule (FS-15; MD-09). Invariant: parts that touch on a cone or on a
// sphere are cut along that contact too: a plug in its seat parts two
// chambers, and an open ball valve is one straight channel, both with the
// CAD kernel's volumes. Breaks when the map of the cone or the sphere turns
// the other way round, or the pole of the map lies in the contact.
#[test]
fn seats_on_a_cone_and_a_sphere_are_tight() {
    let whole = |name: &str, extra: &[(usize, &str)]| {
        let model = model(&format!("flow-assemblies/{name}"));
        assert_eq!(gaps(&model, &[], None).unwrap().len(), 0, "{name}");
        let part = Part::new(&model, &[]).unwrap();
        let mut file = proposed(&part);
        for &(k, space) in extra {
            let o = Opening {
                space: space.into(),
                ..Opening::new(space, Role::Inlet, Vec::new())
            };
            let rim = &part.openings().all[k].rim;
            file.openings.push(mesh_flow::Marked::new(o, rim, ""));
        }
        volumes(&file.domain_of(&part).unwrap())
    };
    let v = whole("seat_valve", &[(0, "above"), (1, "below")]);
    assert_eq!((v[0].0.as_str(), v[1].0.as_str()), ("above", "below"));
    near(v[0].1, 6749.188217, 1e-4, "above");
    near(v[1].1, 1263.967444, 1e-4, "below");
    let v = whole("ball_valve", &[]);
    assert_eq!(v.len(), 1);
    near(v[0].1, 3141.592654, 1e-4, "channel");
}

/// A box of six plates of 1 with room for 10 x 10 x 10 inside, the lid in
/// four bars round a square hole of 2 x 2 on either side of the middle.
fn plates() -> StepBrep {
    let mut m = StepBrep {
        to_metre: 1.0,
        ..StepBrep::default()
    };
    for (name, low, high) in [
        ("floor", [-1.0, -1.0, -1.0], [11.0, 11.0, 0.0]),
        ("left", [-1.0, -1.0, 0.0], [0.0, 11.0, 10.0]),
        ("right", [10.0, -1.0, 0.0], [11.0, 11.0, 10.0]),
        ("front", [0.0, -1.0, 0.0], [10.0, 0.0, 10.0]),
        ("back", [0.0, 10.0, 0.0], [10.0, 11.0, 10.0]),
        ("lid_1", [-1.0, -1.0, 10.0], [11.0, 4.0, 11.0]),
        ("lid_2", [-1.0, 6.0, 10.0], [11.0, 11.0, 11.0]),
        ("lid_3", [-1.0, 4.0, 10.0], [1.0, 6.0, 11.0]),
        ("lid_4", [3.0, 4.0, 10.0], [7.0, 6.0, 11.0]),
        ("lid_5", [9.0, 4.0, 10.0], [11.0, 6.0, 11.0]),
    ] {
        block(&mut m, name, low, high).unwrap();
    }
    m
}

// Keep rule (FS-09, FS-10, FS-15). Invariant: an opening whose rim runs over
// four parts is found and marked by any edge of it, though every one of
// those edges is cut by other parts; blocks that touch each other along one
// edge only stay apart there, and the space round them closes. Breaks when a
// rim follows whole CAD edges, or four faces at one edge are joined into one
// surface.
#[test]
fn rims_run_over_several_parts_and_edges_may_only_touch() {
    let mut m = plates();
    block(&mut m, "low", [4.0, 4.0, 0.0], [5.0, 5.0, 3.0]).unwrap();
    block(&mut m, "beside", [5.0, 5.0, 0.0], [6.0, 6.0, 3.0]).unwrap();
    let part = Part::new(&m, &[]).unwrap();
    let found = part.openings();
    let likely: Vec<_> = (found.all.iter())
        .filter(|f| f.rank == Rank::Likely)
        .collect();
    assert_eq!(likely.len(), 2, "{found:#?}");
    for f in &likely {
        near(f.rim.area, 4.0, 1e-9, "a square hole");
        for e in f.rim.edges() {
            let rim = part.rim_at_edge(e, Some(f.rim.centre)).unwrap();
            assert!((rim.centre - f.rim.centre).length() < 1e-9, "edge {e}");
        }
    }
    let d = proposed(&part).domain_of(&part).unwrap();
    let v = volumes(&d);
    assert_eq!(v.len(), 1);
    // the holes go through the lid of 1
    near(v[0].1 * 1e-9, 1000.0 + 8.0 - 6.0, 1e-9, "room");
}

// Keep rule (MD-06). Invariant: parts that run into each other are refused
// with their names, how deep and where; a part left out of the choice is not
// in the way. Breaks when only faces on one surface are compared: a pin that
// sticks through a wall has none.
#[test]
fn parts_that_run_into_each_other_are_refused() {
    let mut m = plates();
    block(&mut m, "pin", [4.0, 4.0, 5.0], [5.0, 5.0, 10.5]).unwrap();
    let e = Part::new(&m, &[]).err().unwrap();
    assert!(
        e.contains("pin") && e.contains("run into each other"),
        "{e}"
    );
    let names: Vec<&str> = (m.bodies.iter().map(|b| b.name.as_str()))
        .filter(|n| *n != "pin")
        .collect();
    let part = Part::new(&m, &names).unwrap();
    assert_eq!(part.openings().spaces.len(), 1);
}

// Keep rule (FS-16, FS-18). Invariant: parts, the names of the spaces, the
// answer to every gap and the kind and material of the solids survive the
// file, and the file makes the same spaces again; a gap that is not there,
// a solid that is no part and a space nobody named are refused with the
// name. A file of version 1.0 (one part, no spaces) is read. Breaks when an
// answer goes to another gap between the same two parts. The table of
// regions (version 1.2, KoflCraft MD-26) survives the file too: the mesher,
// the measured thickness and the note of a solid and the row of a fluid;
// a mesher that does not go with the kind is refused, a fluid row for a
// space that is not taken is kept, and a file of version 1.1, whose
// solids have no mesher, is read. Breaks when a key of the table is not written,
// or when MurmelCraft's files of 1.1 stop being read. Whether a solid is
// meshed with the fluid (version 1.3, KoflCraft MD-06) survives the file
// row by row, and a file of 1.1 or 1.2, which has no such line, leaves
// every solid out. Breaks when a file written before starts to mesh its
// solids, or when one row's answer goes to all.
#[test]
fn the_file_keeps_parts_gaps_spaces_and_solids() {
    use GapState::{Close, Keep};
    let bytes = fixture("flow-assemblies/loose_pipe");
    let (model, found) = loose_pipe([Keep, Close, Close]);
    let choices: Vec<GapChoice> = found.iter().map(GapChoice::of).collect();
    let part = Part::with_gaps(&model, &[], found).unwrap();
    let mut file = shell_and_tube(&part, false);
    file.source = SourceFile::of("loose_pipe.step", &bytes, part.names());
    file.gaps = choices;
    file.gap_limit = Some(2.5e-4);
    file.keep = vec!["tube".into()];
    file.wall_per_part = true;
    file.solids = solid_parts(&model, &[]).unwrap();
    assert_eq!(file.solids.len(), 4);
    file.solids[1].material = "copper".into();
    file.solids[1].mesher = Some(Mesher::ThinPrisms);
    file.solids[1].thickness = Some(0.002);
    file.solids[1].note = "A thin solid: \"2 mm\".".into();
    file.solids[3].kind = Kind::Porous;
    file.solids[3].mesher = Some(Mesher::Polyhedral);
    file.solids[1].meshed = true;
    file.fluids = vec![Fluid {
        name: "tube".into(),
        material: "water".into(),
        mesher: Some(Mesher::PolyhedralLayers),
        note: String::new(),
    }];
    let text = file.write();
    assert!(text.contains("format_version = \"1.3\""), "{text}");
    assert!(text.contains("thickness_mm = 2.0\n"), "{text}");
    assert_eq!(text.matches("meshed = true\n").count(), 1, "{text}");
    assert_eq!(text.matches("meshed = false\n").count(), 3, "{text}");
    let again = FlowFile::read(&text).unwrap();
    let meshed: Vec<bool> = again.solids.iter().map(|s| s.meshed).collect();
    assert_eq!(meshed, [false, true, false, false]);
    assert_eq!(again.write(), text);
    assert_eq!((&again.solids, &again.source), (&file.solids, &file.source));
    assert_eq!(again.fluids, file.fluids);
    assert_eq!(again.solids[0].mesher, None);
    let back = again.part(&model).unwrap();
    let states: Vec<GapState> = back.gaps().iter().map(|g| g.state).collect();
    assert_eq!(states.iter().filter(|s| **s == Keep).count(), 1);
    // one gap is open and its end not marked: the tube alone does not care
    let e = again.domain(&model).unwrap_err().to_string();
    assert!(e.contains("tank and pipe_left"), "{e}");
    let mut closed = again.clone();
    closed.gaps[0].state = Close;
    let d = closed.domain(&model).unwrap();
    assert_eq!(volumes(&d).len(), 1);
    near(volumes(&d)[0].1, TUBE, 5e-5, "tube");
    let names: Vec<&str> = d.patches.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(
        names,
        ["tube_in", "tube_out", "pipe_left_wall", "pipe_right_wall"]
    );

    let refused = |change: &dyn Fn(&mut FlowFile), word: &str| {
        let mut f = closed.clone();
        change(&mut f);
        let e = f.domain(&model).unwrap_err().to_string();
        assert!(e.contains(word), "{word}: {e}");
    };
    refused(
        &|f| f.gaps[0].faces[0] = vec![1],
        "no gap between tank and pipe_left",
    );
    refused(&|f| f.solids[0].name = "lid".into(), "\"lid\"");
    refused(
        &|f| f.solids[0].mesher = Some(Mesher::PolyhedralLayers),
        "does not go with the kind \"solid\"",
    );
    // a row for a space that is not taken is kept and says nothing
    let mut other = closed.clone();
    other.fluids[0].name = "shell".into();
    assert!(other.domain(&model).is_ok());
    refused(
        &|f| f.fluids[0].mesher = Some(Mesher::ThinPrisms),
        "a fluid takes",
    );
    // a part made a fluid is meshed as one
    let mut made = closed.clone();
    made.solids[0].kind = Kind::Fluid;
    made.solids[0].mesher = Some(Mesher::PolyhedralLayers);
    assert!(made.domain(&model).is_ok());
    refused(&|f| f.keep = vec!["oil".into()], "shell, tube");
    refused(&|f| f.openings[1].opening.space = "gas".into(), "one space");

    let old = "format = \"koflcraft.flow-space\"\nformat_version = \"1.0\"\ninside = []\n\
               [source]\nfile = \"a.step\"\npart = \"tank\"\nblake3 = \"\"\n";
    let old = FlowFile::read(old).unwrap();
    assert_eq!(old.source.parts, ["tank"]);
    assert!(!old.wall_per_part && old.gaps.is_empty());
    let before = "format = \"koflcraft.flow-space\"\nformat_version = \"1.1\"\ninside = []\n\
                  [source]\nfile = \"a.step\"\nparts = [\"tank\"]\nblake3 = \"\"\n\
                  [[solid]]\nname = \"tank\"\nkind = \"solid\"\nmaterial = \"steel\"\n";
    let before = FlowFile::read(before).unwrap();
    assert_eq!(before.solids[0].material, "steel");
    assert_eq!(
        (before.solids[0].mesher, before.solids[0].thickness),
        (None, None)
    );
    assert!(!before.solids[0].meshed);
    assert!(before.fluids.is_empty());
    let table = "format = \"koflcraft.flow-space\"\nformat_version = \"1.2\"\ninside = []\n\
                 [source]\nfile = \"a.step\"\nparts = [\"tank\"]\nblake3 = \"\"\n\
                 [[solid]]\nname = \"tank\"\nkind = \"solid\"\nmaterial = \"steel\"\n\
                 mesher = \"thin_prisms\"\nthickness_mm = 2.0\n";
    let table = FlowFile::read(table).unwrap();
    assert_eq!(table.solids[0].mesher, Some(Mesher::ThinPrisms));
    assert!(!table.solids[0].meshed);
    assert_eq!(SUFFIX, ".flow.toml");
}
