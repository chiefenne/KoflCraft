//! A STEP file with several bodies meshed by `kofl mesh` (MD-06, MD-10,
//! MD-13, MD-14, MD-21): every solid and every closed space between the
//! solids is a cell zone, and the bodies share the faces of their
//! contacts. The models are the small assemblies of
//! `test-fixtures/step-assemblies` (boxes and flat caps, written by
//! `mesh_step::solids::step_file`; `pipe.step` is from a CAD kernel).

use std::process::Command;

use serde_json::{Value, json};

fn mesh(name: &str, settings: Option<Value>) -> (bool, Value, std::path::PathBuf) {
    // tests run side by side and may mesh the same model
    static RUN: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let run = RUN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "kofl-assembly-{}-{}-{run}",
        name.replace(['/', '.'], "-"),
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // a small assembly by its name, another fixture by its path
    let fixtures = format!("{}/../../test-fixtures", env!("CARGO_MANIFEST_DIR"));
    let model = if name.contains('/') {
        format!("{fixtures}/{name}")
    } else {
        format!("{fixtures}/step-assemblies/{name}.step")
    };
    let mut args = vec!["mesh".to_string(), model, "out".to_string()];
    if let Some(s) = settings {
        std::fs::write(dir.join("settings.json"), s.to_string()).unwrap();
        args.extend(["--settings".to_string(), "settings.json".to_string()]);
    }
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(&dir)
        .env_remove("KOFL_JOURNAL")
        .args(&args)
        .output()
        .unwrap();
    let stdout = String::from_utf8(out.stdout).unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    let value = serde_json::from_str(&stdout)
        .or_else(|_| serde_json::from_str(&stderr))
        .unwrap_or_else(|_| json!({"stdout": stdout, "stderr": stderr}));
    (out.status.success(), value, dir)
}

fn read(path: std::path::PathBuf) -> Value {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

/// Keep: the hand-off file is the same, byte for byte, whether the build
/// writes other files of the mesh or not. Without them the faces of the
/// cells move into the hand-off (half the memory of that step; with a copy
/// the heat exchanger at default sizes did not fit a 15 GB machine); with
/// them (`--paraview`) the writers read the cells at the same time and
/// the hand-off works on a copy. Two ways to one file: a ring taken from
/// the wrong cell, or a cell freed too early, shows here as another
/// file. Every other test of an assembly goes one way only.
#[test]
fn the_hand_off_file_is_the_same_with_and_without_the_other_files() {
    let dir = std::env::temp_dir().join(format!("kofl-assembly-two-ways-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let model = format!(
        "{}/../../test-fixtures/step-assemblies/duct.step",
        env!("CARGO_MANIFEST_DIR")
    );
    let file = |out: &str, more: &[&str]| {
        let run = Command::new(env!("CARGO_BIN_EXE_kofl"))
            .current_dir(&dir)
            .env_remove("KOFL_JOURNAL")
            .args(["mesh", &model, out])
            .args(more)
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        std::fs::read(dir.join(out).join("foehncraft.vtkhdf")).unwrap()
    };
    let alone = file("alone", &[]);
    let beside = file("beside", &["--paraview"]);
    assert!(dir.join("beside/volume.vtu").exists());
    assert!(!dir.join("alone/volume.vtu").exists());
    assert!(alone.len() > 100_000, "{}", alone.len());
    assert!(alone == beside, "the two hand-off files differ");
    // five zones and their contacts are in it
    let s = &read(dir.join("alone/mesh-evidence.json"))["summary"];
    assert_eq!(s["zones"].as_array().unwrap().len(), 5, "{s}");
    assert_eq!(s["inverted_faces"], 0, "{s}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The summary of the hand-off mesh of a finished build, after the checks
/// every assembly must pass: no inverted face, no tangled cell.
fn summary(name: &str) -> (Value, Value) {
    let (s, report, _) = summary_with(name, None);
    (s, report)
}

/// [`summary`] of a build with settings, and the settings it wrote out.
fn summary_with(name: &str, settings: Option<Value>) -> (Value, Value, Value) {
    let (ok, result, dir) = mesh(name, settings);
    assert!(ok, "{name}: {result:#}");
    let report = read(dir.join("out/report.json"));
    let evidence = read(dir.join("out/mesh-evidence.json"));
    let written = read(dir.join("out/settings.json"));
    let _ = std::fs::remove_dir_all(&dir);
    let s = evidence["summary"].clone();
    assert_eq!(s["inverted_faces"], 0, "{name}: {s}");
    assert_eq!(s["tangled_cells"], 0, "{name}: {s}");
    (s, report, written)
}

/// (name, kind, volume) of every zone.
fn zones(s: &Value) -> Vec<(String, String, f64)> {
    s["zones"]
        .as_array()
        .unwrap()
        .iter()
        .map(|z| {
            (
                z["name"].as_str().unwrap().to_string(),
                z["kind"].as_str().unwrap().to_string(),
                z["volume"].as_f64().unwrap(),
            )
        })
        .collect()
}

fn check_zones(s: &Value, wanted: &[(&str, &str, f64)]) {
    let found = zones(s);
    assert_eq!(found.len(), wanted.len(), "{found:?}");
    for ((name, kind, volume), (n, k, v)) in found.iter().zip(wanted) {
        assert_eq!((name.as_str(), kind.as_str()), (*n, *k), "{found:?}");
        assert!((volume - v).abs() < 1e-9, "{name}: {volume}, not {v}");
    }
}

fn patch<'a>(s: &'a Value, name: &str) -> &'a Value {
    s["patches"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no patch {name} in {s}"))
}

/// The area of the faces between two zones.
fn contact(s: &Value, a: &str, b: &str) -> Option<f64> {
    s["contacts"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["zones"] == json!([a, b]) || c["zones"] == json!([b, a]))
        .and_then(|c| c["area"].as_f64())
}

/// Invariant (MD-06, MD-10, MD-14): two solids of a STEP file that touch
/// are two zones of one mesh, named after the bodies, each with its exact
/// volume, joined by interior faces with the area of the contact; the
/// outside of each body is a wall patch of its own, and no interface
/// patch is left. Also for a body that stands on a larger face of another,
/// where the rim of the contact lies inside that face. Breaks when the
/// regions on the two sides of a contact are swapped, when the contact is
/// not welded, or when the bodies of a file are meshed as one region. The
/// tests of the surface mesh see the triangles; only these see cells.
#[test]
fn two_solids_that_touch_are_two_zones_with_a_shared_contact() {
    let (s, report) = summary("two_blocks");
    check_zones(&s, &[("left", "solid", 1.0), ("right", "solid", 1.0)]);
    assert_eq!(s["contacts"].as_array().unwrap().len(), 1, "{s}");
    let area = contact(&s, "left", "right").unwrap();
    assert!((area - 1.0).abs() < 1e-9, "{area}");
    for name in ["left_wall", "right_wall"] {
        let p = patch(&s, name);
        assert_eq!(p["role"], "wall");
        assert!((p["area"].as_f64().unwrap() - 5.0).abs() < 1e-9, "{p}");
    }
    assert_eq!(s["patches"].as_array().unwrap().len(), 2, "{s}");
    assert_eq!(report["domains"]["interface"], "internal");

    let (s, _) = summary("block_on_block");
    check_zones(&s, &[("base", "solid", 4.0), ("post", "solid", 1.0)]);
    let area = contact(&s, "base", "post").unwrap();
    assert!((area - 1.0).abs() < 1e-9, "{area}");
    assert!((patch(&s, "base_wall")["area"].as_f64().unwrap() - 15.0).abs() < 1e-9);
    assert!((patch(&s, "post_wall")["area"].as_f64().unwrap() - 5.0).abs() < 1e-9);
}

/// Invariant (MD-06, MD-08): bodies of a STEP file that form groups which
/// touch nowhere are meshed in one mesh all the same: two blocks that
/// touch and a third half a block away give three zones with their exact
/// volumes, one contact, and a wall patch round each body. The report
/// lists the groups (`domains.groups`) and the answer of the command names
/// them in its first sentence, so that a gap that was not meant shows.
/// Breaks when a body that touches nothing is refused again, when the
/// block apart gets no cells (no contact names its region), or when the
/// groups are not told. Every other assembly here hangs together.
#[test]
fn bodies_apart_are_groups_of_one_mesh_and_are_named() {
    let (ok, result, dir) = mesh("blocks_apart", None);
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let s = read(dir.join("out/mesh-evidence.json"))["summary"].clone();
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(
        (&s["inverted_faces"], &s["tangled_cells"]),
        (&json!(0), &json!(0))
    );
    check_zones(
        &s,
        &[
            ("left", "solid", 1.0),
            ("right", "solid", 1.0),
            ("far", "solid", 1.0),
        ],
    );
    assert_eq!(s["contacts"].as_array().unwrap().len(), 1, "{s}");
    assert!((contact(&s, "left", "right").unwrap() - 1.0).abs() < 1e-9);
    assert!((patch(&s, "far_wall")["area"].as_f64().unwrap() - 6.0).abs() < 1e-9);
    assert_eq!(
        report["domains"]["groups"],
        json!([["left", "right"], ["far"]])
    );
    let next = result["next"].as_str().unwrap();
    assert!(
        next.starts_with(
            "The mesh holds 2 groups of regions that touch nowhere: (left, right), (far)."
        ),
        "{next}"
    );
    // one group is not spoken of
    let (ok, result, dir) = mesh("two_blocks", None);
    assert!(ok, "{result:#}");
    let report = read(dir.join("out/report.json"));
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(report["domains"]["groups"], json!([["left", "right"]]));
    assert!(
        result["next"].as_str().unwrap().starts_with("Open "),
        "{result}"
    );
}

/// Invariant (MD-06, MD-13, MD-19): the room that six plates close
/// between them is a fluid zone of its own with the room's volume, and
/// its side of every wall grows the wall layers; the plates are solids
/// without layers. Along the twelve edges of the room three regions meet
/// (two plates and the fluid): the points there are welded into one for
/// all three. Breaks when a closed space gets no region, when layers grow
/// into a solid, or when the weld joins only two of the three copies of a
/// point (the hand-off then refuses a face without a neighbour: this test
/// failed that way before the weld took every copy). No other test has a
/// line where three regions meet.
#[test]
fn the_room_between_six_plates_is_a_fluid_with_wall_layers() {
    let (s, report) = summary("room");
    check_zones(
        &s,
        &[
            ("floor", "solid", 0.392),
            ("roof", "solid", 0.392),
            ("west", "solid", 0.28),
            ("east", "solid", 0.28),
            ("south", "solid", 0.2),
            ("north", "solid", 0.2),
            ("space_1", "fluid", 1.0),
        ],
    );
    // 6 walls of the room and 12 contacts of two plates
    assert_eq!(s["contacts"].as_array().unwrap().len(), 18, "{s}");
    for plate in ["floor", "roof", "west", "east", "south", "north"] {
        let area = contact(&s, plate, "space_1").unwrap();
        assert!((area - 1.0).abs() < 1e-9, "{plate}: {area}");
    }
    let layered: Vec<(&str, bool)> = report["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| (p["name"].as_str().unwrap(), p["layered"] == true))
        .collect();
    for (name, grows) in &layered {
        assert_eq!(
            *grows,
            name.starts_with("space_1_to_"),
            "{name}: layers only on the fluid's side of a wall ({layered:?})"
        );
    }
    assert_eq!(layered.iter().filter(|l| l.1).count(), 6, "{layered:?}");
}

/// Invariant (MD-06, MD-18, MD-19): surface bodies over the openings of a
/// duct close its inside into a space, which is named by the word the
/// caps share (`water`) and is a fluid zone; each cap is a boundary patch
/// with its own name and the role its name says, turned outward whichever
/// way its face looks in the file. Breaks when a cap that faces into the
/// space is not turned (the outer boundary is then no closed shell), when
/// caps become walls, or when the space is not named after them. The room
/// has no caps and no openings.
#[test]
fn a_duct_with_caps_is_a_named_fluid_with_inlet_and_outlet() {
    let (s, _) = summary("duct");
    check_zones(
        &s,
        &[
            ("floor", "solid", 0.56),
            ("roof", "solid", 0.56),
            ("south", "solid", 0.4),
            ("north", "solid", 0.4),
            ("water", "fluid", 2.0),
        ],
    );
    for (name, role) in [("water_inlet", "inlet"), ("water_outlet", "outlet")] {
        let p = patch(&s, name);
        assert_eq!(p["role"], role, "{p}");
        assert!((p["area"].as_f64().unwrap() - 1.0).abs() < 1e-9, "{p}");
    }
    assert_eq!(s["patches"].as_array().unwrap().len(), 6, "{s}");
    assert_eq!(s["contacts"].as_array().unwrap().len(), 8, "{s}");
}

/// Invariant (MD-06): one solid with caps is an assembly too. A pipe with
/// a surface body on each end (`pipe.step`, from a CAD kernel, mm) is two
/// zones, the pipe and the water its caps close, with the volumes of the
/// kernel within the polygons of the start mesh, an inlet and an outlet
/// under the names of the caps, and the pipe's outside as its wall. Breaks
/// when a file counts as an assembly only from two solids on: the caps
/// then go into the mesh of the one body, whose start mesh is open at
/// their rims. Every other assembly here has two solids or more.
#[test]
fn one_solid_with_caps_is_a_solid_and_its_fluid() {
    let (s, _) = summary("pipe");
    let found = zones(&s);
    let names: Vec<(&str, &str)> = (found.iter())
        .map(|(n, k, _)| (n.as_str(), k.as_str()))
        .collect();
    assert_eq!(names, [("pipe", "solid"), ("water", "fluid")]);
    // the CAD kernel's volumes (m3; `make.py` gives them in mm3)
    for ((name, _, volume), exact) in found.iter().zip([6785.840132e-9, 12063.715790e-9]) {
        assert!((volume / exact - 1.0).abs() < 2e-3, "{name}: {volume}");
    }
    for (name, role) in [("water_inlet", "inlet"), ("water_outlet", "outlet")] {
        assert_eq!(patch(&s, name)["role"], role);
    }
    assert_eq!(patch(&s, "pipe_wall")["role"], "wall");
    // the bore: a cylinder of 8 mm radius, 60 mm long
    let bore = contact(&s, "pipe", "water").unwrap();
    let exact = 2.0 * std::f64::consts::PI * 0.008 * 0.06;
    assert!((bore / exact - 1.0).abs() < 2e-3, "{bore}");
}

/// Invariant (MD-26): what the table of regions answers under `settings`
/// is a settings file of `kofl mesh`: the mesh has the kinds and
/// materials of the table's rows, for every region, the fluid too.
/// Breaks when the table writes a name the mesher does not know (a body
/// name that is not the zone name), a key the settings refuse (the
/// `mesher` of a thin plate), or a material the hand-off does not take. The table's own tests do not
/// build a mesh, and the test below writes its list by hand.
#[test]
fn the_list_of_the_table_of_regions_is_what_the_mesh_is_built_with() {
    let dir = std::env::temp_dir().join(format!("kofl-assembly-table-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("input.json");
    let ask = json!({"file": "test-fixtures/step-assemblies/duct.step", "regions": [
        {"name": "*", "material": "steel"},
        {"name": "water", "material": "glycol"},
    ]});
    std::fs::write(&input, ask.to_string()).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../.."))
        .env_remove("KOFL_JOURNAL")
        .args(["call", "domain.propose", "--input", input.to_str().unwrap()])
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let table: Value = serde_json::from_slice(&out.stdout).unwrap();
    let settings = table["result"]["settings"].clone();
    assert_eq!(settings["domains"]["regions"].as_array().unwrap().len(), 5);
    let (s, report, _) = summary_with("duct", Some(settings));
    // the four plates are thin: the table's list asks swept prisms
    assert_eq!(report["swept_cells"].as_array().unwrap().len(), 4);
    let found: Vec<(&str, &str, &str)> = s["zones"]
        .as_array()
        .unwrap()
        .iter()
        .map(|z| {
            (
                z["name"].as_str().unwrap(),
                z["kind"].as_str().unwrap(),
                z["material"].as_str().unwrap_or("none"),
            )
        })
        .collect();
    assert_eq!(
        found,
        [
            ("floor", "solid", "steel"),
            ("roof", "solid", "steel"),
            ("south", "solid", "steel"),
            ("north", "solid", "steel"),
            ("water", "fluid", "glycol"),
        ]
    );
}

/// Invariant (MD-24): a plate with `mesher: thin_prisms` is built as a
/// sweep: three cells through its thickness over every point of its
/// start face (a face of a plate without holes has
/// `1 + (triangles + rim edges) / 2` points), with its exact volume. Its
/// neighbours are built as before and join it face by face: the contacts
/// keep their areas, no interface patch is left, and no face is inverted.
/// The same when only one plate is swept (its neighbours are polyhedral
/// solids and the fluid with its layers) and when all four are (a
/// contact between two swept plates has no cells of the scaffold on
/// either side). The report lists every swept solid, and the settings
/// written out keep the mesher. Breaks when the corners of the prisms are
/// not the points of the neighbour's faces (the weld then leaves both
/// sides as boundary and a contact is missing), when the tetrahedra of a
/// swept solid are not taken out (its zone holds its volume twice), when
/// two swept plates take different corners on their contact, or when the
/// `mesher` of the settings is ignored (no row in `swept_cells`). The
/// tests of the block in mesh-algorithms build one block alone; no other
/// test joins swept cells to a mesh.
#[test]
fn thin_plates_are_swept_prisms_three_cells_across() {
    let plates = ["floor", "roof", "south", "north"];
    for swept in [&plates[..1], &plates[..]] {
        let list: Vec<Value> = swept
            .iter()
            .map(|name| json!({"name": name, "mesher": "thin_prisms"}))
            .collect();
        let settings = json!({"domains": {"regions": list}});
        let (s, report, written) = summary_with("duct", Some(settings));
        check_zones(
            &s,
            &[
                ("floor", "solid", 0.56),
                ("roof", "solid", 0.56),
                ("south", "solid", 0.4),
                ("north", "solid", 0.4),
                ("water", "fluid", 2.0),
            ],
        );
        assert_eq!(s["patches"].as_array().unwrap().len(), 6, "{s}");
        assert_eq!(s["contacts"].as_array().unwrap().len(), 8, "{s}");
        for (a, b, area) in [
            ("floor", "water", 2.0),
            ("floor", "south", 0.4),
            ("roof", "north", 0.4),
            ("south", "water", 2.0),
        ] {
            let found = contact(&s, a, b).unwrap();
            assert!((found - area).abs() < 1e-9, "{a}, {b}: {found}");
        }
        let rows = report["swept_cells"].as_array().unwrap();
        let surfaces = report["scaffold"]["build"]["swept_surfaces"]
            .as_array()
            .unwrap();
        assert_eq!((rows.len(), surfaces.len()), (swept.len(), swept.len()));
        for ((row, surface), name) in rows.iter().zip(surfaces).zip(swept) {
            assert_eq!(
                (&row["region"], &surface["body"]),
                (&json!(name), &json!(name))
            );
            assert_eq!(
                (&surface["swept"], &surface["layers"]),
                (&json!(true), &json!(3))
            );
            let count = |v: &Value| v.as_u64().unwrap();
            let points =
                1 + (count(&surface["start_triangles"]) + count(&surface["rim_edges"])) / 2;
            assert_eq!(count(&row["cells"]), 3 * points, "{row} {surface}");
            assert_eq!(row["columns_cut"], 0, "{row}");
            let zone = (s["zones"].as_array().unwrap().iter())
                .find(|z| z["name"] == *name)
                .unwrap();
            assert_eq!(zone["cells"], row["cells"], "{zone}");
            let volume = row["volume"].as_f64().unwrap();
            assert!((volume - zone["volume"].as_f64().unwrap()).abs() < 1e-9);
            assert_eq!(row["corners_left_flat"], 0, "{row}");
            let angle = row["maximum_inner_non_orthogonality"].as_f64().unwrap();
            assert!(angle < 80.0, "{row}");
            let kept = (written["domains"]["regions"].as_array().unwrap().iter())
                .find(|r| r["name"] == *name)
                .unwrap();
            assert_eq!(kept["mesher"], "thin_prisms", "{kept}");
        }
    }
}

/// (name, kind, volume in mm³) of the zones a round assembly must give;
/// curved faces are cut into flat ones, so a volume holds to 0.6 % and
/// the sum to 0.3 %.
fn check_round_zones(s: &Value, wanted: &[(&str, &str, f64)]) {
    let found = zones(s);
    assert_eq!(found.len(), wanted.len(), "{found:?}");
    let mut sums = (0.0, 0.0);
    for ((name, kind, volume), (n, k, v)) in found.iter().zip(wanted) {
        assert_eq!((name.as_str(), kind.as_str()), (*n, *k), "{found:?}");
        let volume = 1e9 * volume;
        assert!(
            (volume / v - 1.0).abs() < 6e-3,
            "{name}: {volume} mm3, not {v}"
        );
        sums = (sums.0 + volume, sums.1 + v);
    }
    assert!((sums.0 / sums.1 - 1.0).abs() < 3e-3, "{sums:?}");
}

/// The area in mm² of the contact between two zones holds to 0.5 %.
fn check_round_contact(s: &Value, a: &str, b: &str, area: f64) {
    let found = 1e6 * contact(s, a, b).unwrap_or_else(|| panic!("no contact {a}|{b}: {s}"));
    assert!(
        (found / area - 1.0).abs() < 5e-3,
        "{a}|{b}: {found} mm2, not {area}"
    );
}

const PI: f64 = std::f64::consts::PI;

/// Invariant (MD-06, MD-10, MD-14): solids a CAD kernel wrote that touch
/// on a cylinder are zones of one mesh joined by interior faces, with the
/// default settings: a shaft in its sleeve (the whole bore), a collar
/// round the middle of a shaft (the rims of the contact lie inside the
/// shaft's face), and a block in the corner of a bracket (a contact on
/// two planes that meet in an edge inside the mesh, exact to rounding).
/// Volumes and contact areas are those of the CAD kernel to the accuracy
/// of flat faces, no face is inverted and no cell tangled. Breaks when
/// the cell of the bracket round the edge of its contact is left whole
/// (one bent face per cell pair then cuts the edge off: 783 mm² of 800),
/// when the two sides of a
/// curved contact get different points (the weld leaves an interface
/// patch and the contact is missing) or when a rim inside a cylinder face
/// is lost; the box fixtures have flat contacts only, and the heat
/// exchanger is a full run.
#[test]
fn solids_that_touch_on_a_cylinder_are_zones_with_a_shared_contact() {
    let (s, _) = summary("shaft_in_sleeve");
    check_round_zones(
        &s,
        &[
            ("sleeve", "solid", 2560.0 * PI),
            ("shaft", "solid", 1440.0 * PI),
        ],
    );
    check_round_contact(&s, "sleeve", "shaft", 480.0 * PI);
    let (s, _) = summary("collar_on_shaft");
    check_round_zones(
        &s,
        &[
            ("shaft", "solid", 1440.0 * PI),
            ("collar", "solid", 1024.0 * PI),
        ],
    );
    check_round_contact(&s, "shaft", "collar", 192.0 * PI);
    // the edge where the two planes of this contact meet is kept: the
    // cell of the bracket round it is split, one part per plane, so the
    // flat faces are exact as on the box fixtures
    let (s, _) = summary("l_bracket");
    let found = zones(&s);
    assert_eq!(found.len(), 2, "{found:?}");
    for ((name, _, volume), wanted) in found.iter().zip([10000.0, 8000.0]) {
        assert!(
            (1e9 * volume / wanted - 1.0).abs() < 1e-9,
            "{name}: {volume}"
        );
    }
    let area = 1e6 * contact(&s, "bracket", "block").unwrap();
    assert!((area - 800.0).abs() < 1e-6, "{area}");
}

/// Invariant (MD-06, MD-10, MD-21): a round bore closed by two caps is a
/// fluid zone named after its caps, with wall layers, between the solids
/// a CAD kernel wrote, with the default settings: two pipes end to end
/// (one fluid that wets two solids along one cylinder, the pipes in
/// contact on a ring) and a tube in the bore of a block (block, tube wall
/// and water nested on two cylinders). The caps are the patches
/// `water_inlet` and `water_outlet`. Breaks when the fluid's side of a
/// curved contact is not layered, when the ring between the pipes is
/// welded to the bore, or when a cap's disc is not cut out of the plane
/// of the pipe's end face.
#[test]
fn a_round_bore_between_caps_is_a_fluid_inside_its_tube() {
    let (s, _) = summary("two_pipes");
    check_round_zones(
        &s,
        &[
            ("pipe_a", "solid", 1080.0 * PI),
            ("pipe_b", "solid", 1080.0 * PI),
            ("water", "fluid", 3840.0 * PI),
        ],
    );
    check_round_contact(&s, "pipe_a", "pipe_b", 36.0 * PI);
    check_round_contact(&s, "pipe_a", "water", 480.0 * PI);
    check_round_contact(&s, "pipe_b", "water", 480.0 * PI);
    for cap in ["water_inlet", "water_outlet"] {
        let area = 1e6 * patch(&s, cap)["area"].as_f64().unwrap();
        assert!((area / (64.0 * PI) - 1.0).abs() < 2e-3, "{cap}: {area}");
    }
    let (s, _) = summary("tube_in_block");
    check_round_zones(
        &s,
        &[
            ("block", "solid", 80000.0 - 5000.0 * PI),
            ("tube", "solid", 1800.0 * PI),
            ("water", "fluid", 3200.0 * PI),
        ],
    );
    check_round_contact(&s, "block", "tube", 1000.0 * PI);
    check_round_contact(&s, "tube", "water", 800.0 * PI);
}

fn with_swept(mut settings: Value, names: &[&str]) -> Value {
    let list: Vec<Value> = names
        .iter()
        .map(|name| json!({"name": name, "mesher": "thin_prisms"}))
        .collect();
    settings["domains"] = json!({"regions": list});
    settings
}

/// (swept, why) of a solid in the report's list of swept surfaces.
fn swept_row(report: &Value, body: &str) -> (bool, String) {
    let rows = report["scaffold"]["build"]["swept_surfaces"]
        .as_array()
        .unwrap();
    let row = rows
        .iter()
        .find(|r| r["body"] == body)
        .unwrap_or_else(|| panic!("no row for {body} in {rows:?}"));
    (
        row["swept"].as_bool().unwrap(),
        row["why"].as_str().unwrap_or("").to_string(),
    )
}

/// Invariant (MD-24): a tube wall with `mesher: thin_prisms` is built as
/// a sweep from one of its cylinders to the other, three cells across,
/// between polyhedral neighbours, in an assembly small enough for the
/// fast run: the thin tube through a plate (the plate round it and the
/// water in it stay polyhedral), and the plate alone swept round the
/// polyhedral tube. Zones and contacts keep their volumes and areas, the
/// swept solid has no inner face above 70 degrees, no face is inverted
/// and no cell tangled. The row of the swept tube says which lengths its
/// start side was meshed for (`start_edges`: shorter along the axis, so
/// that the bore does not carry the squeeze of the sweep alone); the row
/// of the plate has none. Of two pipes end to end only the first is swept:
/// the second is given back with the reason and built of polyhedra, and
/// the mesh is still whole. Breaks when the two ends of a tube's sweep
/// lose their likeness in the scaffold, when a solid that is given back
/// takes the build down with it, when the corners of the cells on a
/// strip go back onto the strip's middle line a third of a row apart
/// (the tube swept with the plate then has 4 cut columns and 4 faces
/// above 70 degrees on the plate's narrow strips), or when the volume of
/// the cells beside swept solids is compared with the surface after
/// their curved faces are joined (tube and plate swept at once are then
/// refused, "mesh volume differs"); before these fixtures only the full
/// run of the heat exchanger swept a tube or gave a solid back.
#[test]
fn a_thin_tube_wall_is_swept_prisms_in_a_small_assembly() {
    let zones_wanted = [
        ("plate", "solid", 6400.0 - 256.0 * PI),
        ("tube", "solid", 600.0 * PI),
        ("water", "fluid", 1960.0 * PI),
    ];
    for swept in ["tube", "plate"] {
        let settings = with_swept(json!({}), &[swept]);
        let (s, report, _) = summary_with("tube_through_plate", Some(settings));
        check_round_zones(&s, &zones_wanted);
        check_round_contact(&s, "plate", "tube", 64.0 * PI);
        check_round_contact(&s, "tube", "water", 560.0 * PI);
        assert_eq!(swept_row(&report, swept), (true, String::new()));
        let cells = report["swept_cells"].as_array().unwrap();
        assert_eq!(cells.len(), 1, "{cells:?}");
        assert_eq!(cells[0]["region"], swept);
        assert_eq!(cells[0]["inner_faces_above_70"], 0, "{cells:?}");
        // the outside of the tube wall (8 mm, bore 7 mm) is meshed for a
        // radius 0.35 of the way to the bore: edges along the axis are
        // aimed at 7.65 / 8 of the free length; a plate has no such aim
        let rows = report["scaffold"]["build"]["swept_surfaces"]
            .as_array()
            .unwrap();
        let row = rows.iter().find(|r| r["body"] == swept).unwrap();
        if swept == "tube" {
            let along = row["start_edges"]["along_axis"].as_f64().unwrap();
            assert!((along - 0.95625).abs() < 1e-9, "{row}");
            assert_eq!(row["start_edges"]["round_axis"], 1.0, "{row}");
        } else {
            assert!(row["start_edges"].is_null(), "{row}");
        }
    }
    // tube and plate swept at once: all that is left in the scaffold is
    // the water, whose cells share curved faces with the tube's prisms
    let settings = with_swept(json!({}), &["plate", "tube"]);
    let (s, report, _) = summary_with("tube_through_plate", Some(settings));
    check_round_zones(&s, &zones_wanted);
    check_round_contact(&s, "plate", "tube", 64.0 * PI);
    check_round_contact(&s, "tube", "water", 560.0 * PI);
    for body in ["plate", "tube"] {
        assert_eq!(swept_row(&report, body), (true, String::new()));
    }
    // the plate's strips lie in the start end of the tube, some of them
    // a third as wide as a row is high: the tube's cells on them are
    // whole and none of their faces is steep
    for row in report["swept_cells"].as_array().unwrap() {
        assert_eq!(row["columns_cut"], 0, "{row}");
        assert_eq!(row["inner_faces_above_70"], 0, "{row}");
    }
    let settings = with_swept(json!({}), &["pipe_a", "pipe_b"]);
    let (s, report, _) = summary_with("two_pipes", Some(settings));
    check_round_zones(
        &s,
        &[
            ("pipe_a", "solid", 1080.0 * PI),
            ("pipe_b", "solid", 1080.0 * PI),
            ("water", "fluid", 3840.0 * PI),
        ],
    );
    check_round_contact(&s, "pipe_a", "pipe_b", 36.0 * PI);
    assert!(swept_row(&report, "pipe_a").0);
    let (swept, why) = swept_row(&report, "pipe_b");
    assert!(!swept && why.contains("swept before"), "{why}");
}

/// Invariant (MD-06, MD-24): a round solid with `mesher: thin_prisms`
/// is swept with the default settings where it is most of the model, and
/// where the points of its tube wall leave a dual polygon with a corner
/// turned in: the sleeve round a shaft, the collar on a shaft, and the
/// tube between a block and its water. Volumes and contacts are the CAD
/// kernel's, no face is inverted and no cell tangled. Breaks when the
/// wall of an assembly is measured against its own start mesh and not
/// against the exact CAD faces (the collar's wall then stays too coarse
/// for its sweep, and the sleeve fails the volume check), or when a
/// column of prisms over such a polygon is built in one piece (the tube
/// in the block then has two tangled cells).
#[test]
fn round_solids_are_swept_with_the_default_settings() {
    type Zone<'a> = (&'a str, &'a str, f64);
    let cases: [(&str, &str, &[Zone]); 3] = [
        (
            "shaft_in_sleeve",
            "sleeve",
            &[
                ("sleeve", "solid", 2560.0 * PI),
                ("shaft", "solid", 1440.0 * PI),
            ],
        ),
        (
            "collar_on_shaft",
            "collar",
            &[
                ("shaft", "solid", 1440.0 * PI),
                ("collar", "solid", 1024.0 * PI),
            ],
        ),
        (
            "tube_in_block",
            "tube",
            &[
                ("block", "solid", 80000.0 - 5000.0 * PI),
                ("tube", "solid", 1800.0 * PI),
                ("water", "fluid", 3200.0 * PI),
            ],
        ),
    ];
    for (file, swept, zones_wanted) in cases {
        let settings = with_swept(json!({}), &[swept]);
        let (s, report, _) = summary_with(file, Some(settings));
        check_round_zones(&s, zones_wanted);
        assert_eq!(swept_row(&report, swept), (true, String::new()), "{file}");
    }
}

/// Invariant (MD-06, MD-10): the caps of small round ports (radius 6 and
/// 7 mm) pass the default limit on the area of a patch: the wall of an
/// assembly is refined until it meets the exact CAD faces. Breaks when
/// the area of a cap is compared with its own coarse start mesh, which
/// no finer tolerance can then meet.
#[test]
fn small_round_caps_meet_the_default_area_limit() {
    let (s, _) = summary("tube_through_plate");
    check_round_zones(
        &s,
        &[
            ("plate", "solid", 6400.0 - 256.0 * PI),
            ("tube", "solid", 600.0 * PI),
            ("water", "fluid", 1960.0 * PI),
        ],
    );
    for cap in ["water_inlet", "water_outlet"] {
        let area = 1e6 * patch(&s, cap)["area"].as_f64().unwrap();
        assert!((area / (49.0 * PI) - 1.0).abs() < 2e-3, "{cap}: {area}");
    }
}

/// Zones by name and kind, each within `within` of its CAD volume (mm³).
fn check_cad_zones(s: &Value, wanted: &[(&str, &str, f64)], within: f64) {
    let found = zones(s);
    assert_eq!(found.len(), wanted.len(), "{found:?}");
    for ((name, kind, volume), (n, k, v)) in found.iter().zip(wanted) {
        assert_eq!((name.as_str(), kind.as_str()), (*n, *k), "{found:?}");
        assert!(
            (volume / (v * 1e-9) - 1.0).abs() < within,
            "{name}: {volume}"
        );
    }
}

/// The contact of two zones within `within` of `area` (mm²).
fn check_cad_contact(s: &Value, a: &str, b: &str, area: f64, within: f64) {
    let found = contact(s, a, b).unwrap_or_else(|| panic!("no contact {a} | {b}"));
    assert!(
        (found / (area * 1e-6) - 1.0).abs() < within,
        "{a} | {b}: {found}"
    );
}

/// Invariant (MD-06, MD-10, MD-14): a soft part clamped between two
/// others is a zone of its own with both contacts whole: two flanged
/// pipes with a gasket of 2 mm between the flanges are three solids
/// round one fluid, the gasket touches each flange over its whole ring
/// (π (20² − 8²) mm²) and the water over its bore (2π · 8 · 2 mm²), and
/// the water runs through all three. Breaks when a thin body between two
/// contacts on parallel planes loses a contact or its bore, or when the
/// three bores in one line (three cylinders of one radius that meet at
/// two rings) do not close the water. The other files with a ring
/// contact (`two_pipes`) have no third body between the two.
#[test]
fn flanges_with_a_gasket_are_three_solids_round_one_fluid() {
    let (s, _) = summary("flanges_with_gasket");
    let pi = std::f64::consts::PI;
    check_cad_zones(
        &s,
        &[
            ("pipe_a", "solid", 8105.309046),
            ("gasket", "solid", 2111.150263),
            ("pipe_b", "solid", 8105.309046),
            ("water", "fluid", 12465.839649),
        ],
        2e-3,
    );
    for flange in ["pipe_a", "pipe_b"] {
        check_cad_contact(&s, flange, "gasket", pi * (400.0 - 64.0), 2e-3);
    }
    check_cad_contact(&s, "gasket", "water", 2.0 * pi * 8.0 * 2.0, 2e-3);
    assert!(contact(&s, "pipe_a", "pipe_b").is_none());
    for (name, role) in [("water_inlet", "inlet"), ("water_outlet", "outlet")] {
        assert_eq!(patch(&s, name)["role"], role);
    }
}

/// Invariant (MD-06, MD-10, PRI-02): a valve is meshed with its plug
/// lifted and with its plug on the seat. Lifted, the water is one zone
/// round the plug, and plug and body touch only in the stem's guide
/// (2π · 3 · 15 mm²); only the plug's outer wall and the two caps ask
/// for a finer surface, and the body keeps its triangles. Seated, the
/// contact has the band of the seat cone
/// as well (2π · 8.5 · 3√2 mm² more), and the water is two zones, `water`
/// at the inlet and `water_2` at the outlet, that end in wedges of 45°
/// between plug and seat. Breaks when the wall layers get no height at
/// the tip of such a wedge (the closed valve then ended with "193 of
/// 48761 cells fail the solver rules ... pyramids 193"), when a contact
/// on a cone is lost, or when the two sides of a closed valve are one
/// fluid. The fast test of the sharp edge
/// (`a_duct_with_a_sharp_edge_keeps_its_wall_layers_at_the_edge`) has no
/// contact that ends in the wedge; no other file has a cone.
#[test]
#[ignore = "full run: a valve, open and closed (about 1 minute)"]
fn a_valve_is_meshed_with_its_plug_lifted_and_on_the_seat() {
    let pi = std::f64::consts::PI;
    let guide = 2.0 * pi * 3.0 * 15.0;
    // the plug is small and round (a stem of 3 mm): 0.3 % on its volume
    let (s, report) = summary("valve");
    // nothing asks for a finer surface: the end of the stem (a disc of
    // 3 mm) and the two caps are judged by the faces of their cells
    // (1,283 cells more when their triangles decided, 49,105 against
    // 47,822, and 64,227 when the whole surface was meshed finer for
    // them; the mesh has 51,722 cells since the inner points stand
    // closer to the wall)
    let again = &report["scaffold"]["build"]["wall_tolerance"];
    assert!(again.is_null(), "{again}");
    assert!(s["cells"].as_u64().unwrap() < 52_500, "{}", s["cells"]);
    let stem = 1e6 * patch(&s, "plug_wall")["area"].as_f64().unwrap();
    assert!((stem / (9.0 * pi) - 1.0).abs() < 2e-3, "{stem}");
    check_cad_zones(
        &s,
        &[
            ("body", "solid", 82485.938030),
            ("plug", "solid", 1601.165056),
            ("water", "fluid", 11912.896594),
        ],
        3e-3,
    );
    check_cad_contact(&s, "body", "plug", guide, 3e-3);
    let (s, _) = summary("valve_closed");
    let found = zones(&s);
    let names: Vec<(&str, &str)> = (found.iter())
        .map(|(n, k, _)| (n.as_str(), k.as_str()))
        .collect();
    assert_eq!(
        names,
        [
            ("body", "solid"),
            ("plug", "solid"),
            ("water", "fluid"),
            ("water_2", "fluid")
        ]
    );
    for (k, exact) in [(0, 82485.938030), (1, 1705.884811)] {
        assert!(
            (found[k].2 / (exact * 1e-9) - 1.0).abs() < 3e-3,
            "{found:?}"
        );
    }
    // the CAD kernel gives the two waters as one volume
    let water = found[2].2 + found[3].2;
    assert!((water / 11808.176708e-9 - 1.0).abs() < 3e-3, "{found:?}");
    assert!(found[2].2 < found[3].2, "{found:?}");
    let seat = 2.0 * pi * 8.5 * 3.0 * 2f64.sqrt();
    check_cad_contact(&s, "body", "plug", guide + seat, 3e-3);
    assert_eq!(patch(&s, "water_inlet")["role"], "inlet");
    assert_eq!(patch(&s, "water_outlet")["role"], "outlet");
}

/// Invariant (MD-06, MD-10, MD-14): solids that touch on a sphere are
/// zones of one mesh with the contact meshed once on the sphere: a ball
/// half in a socket (2π · 8² mm²), a ball between two sockets 4 mm apart
/// (a cap of 2π · 8 · 6 mm² each, the blocks do not touch), and a pin
/// with a round end in a hole with a round bottom, whose contact runs
/// from the cylinder on to half a sphere (2π · 5 · 10 + 2π · 5² mm²).
/// Breaks when the surface mesh of a contact on a sphere does not close
/// (a face of a sphere without a seam, or with its poles inside), or
/// when the regions on the two sides are swapped; the join's tests cut
/// the sphere into triangles but build no cells. The contacts are a
/// little smaller than the sphere (0.3 % and 0.5 %): the cells' faces on
/// them are flat between their corners.
#[test]
fn solids_that_touch_on_a_sphere_are_zones_with_a_shared_contact() {
    let pi = std::f64::consts::PI;
    let ball = 2144.660585;
    let (s, _) = summary("ball_in_socket");
    check_cad_zones(
        &s,
        &[("block", "solid", 9727.669708), ("ball", "solid", ball)],
        2e-3,
    );
    check_cad_contact(&s, "block", "ball", 128.0 * pi, 3e-3);
    let (s, _) = summary("ball_between_sockets");
    check_cad_zones(
        &s,
        &[
            ("low", "solid", 3929.415987),
            ("high", "solid", 3929.415987),
            ("ball", "solid", ball),
        ],
        2e-3,
    );
    for block in ["low", "high"] {
        check_cad_contact(&s, block, "ball", 96.0 * pi, 3e-3);
    }
    assert!(contact(&s, "low", "high").is_none());
    let (s, _) = summary("round_pin_in_hole");
    check_cad_zones(
        &s,
        &[
            ("block", "solid", 10472.802449),
            ("pin", "solid", 1518.436449),
        ],
        2e-3,
    );
    check_cad_contact(&s, "block", "pin", 150.0 * pi, 5e-3);
}

/// Invariant (MD-14): every zone of an assembly holds the volume of its
/// body in the CAD model within the geometry limit (0.2 %), and the
/// evidence says so zone by zone (`cad_volume`, `volume_error`). A pin of
/// 5 mm radius in a block is an eighth of the two; at the default sizes
/// the cells' faces on its round contact take 0.37 % of the pin and give
/// them to the block, and the volume inside the outer boundary, a box,
/// shows nothing of it. So the surface is meshed finer, and the report
/// names the zone that asked for it. A thin tube through a plate gains
/// where the pin loses (its bore is the larger share of its surface) and
/// stays within the limit once its faces and its two small caps, which
/// ask too, are meshed finer; the report names the cap that was furthest
/// off. Breaks
/// when the surface mesh is held to the outer boundary alone, when a
/// zone is judged by the flat triangles of its contacts (twice what its
/// cells miss, with the wrong sign for the tube), or when the finished
/// mesh is not checked zone by zone. The other tests of round contacts
/// read volumes this test makes hold, and none reads the evidence's two
/// keys.
#[test]
fn every_zone_of_an_assembly_holds_the_volume_of_its_body() {
    let (s, report) = summary("round_pin_in_hole");
    let pin = &s["zones"][1];
    assert_eq!(pin["name"], "pin");
    let (volume, cad) = (
        pin["volume"].as_f64().unwrap(),
        pin["cad_volume"].as_f64().unwrap(),
    );
    assert!((cad / 1518.436449e-9 - 1.0).abs() < 1e-4, "{cad}");
    let error = pin["volume_error"].as_f64().unwrap();
    assert!((error - (volume / cad - 1.0)).abs() < 1e-12, "{error}");
    assert!(error.abs() < 2e-3 && error < -1e-3, "{error}");
    let block = s["zones"][0]["volume_error"].as_f64().unwrap();
    assert!(block > 0.0 && block < 5e-4, "{block}");
    let again = &report["scaffold"]["build"]["wall_tolerance"];
    let why = again["why"].as_str().unwrap();
    assert!(
        why.starts_with("the zone pin at tolerance") && why.contains("the volume of its body"),
        "{why}"
    );
    assert_eq!(again["misses"].as_array().unwrap().len(), 2, "{again}");

    let (s, report) = summary("tube_through_plate");
    let errors: Vec<f64> = (s["zones"].as_array().unwrap().iter())
        .map(|z| z["volume_error"].as_f64().unwrap())
        .collect();
    // plate, tube, water
    assert!(errors.iter().all(|e| e.abs() < 2e-3), "{errors:?}");
    assert!(errors[1] > 1e-3 && errors[2] < -5e-4, "{errors:?}");
    let why = &report["scaffold"]["build"]["wall_tolerance"]["why"];
    assert!(
        why.as_str().unwrap().starts_with("the zone tube at"),
        "{why}"
    );
}

/// Invariant (MD-14): a patch is judged by the faces its cells will have,
/// not by the triangles of the surface mesh. The two caps of the tube in
/// a block (discs of 8 mm) are 0.26 % small as triangles, over the limit
/// of 0.2 %, and 0.07 % small as the cells hold them, whose faces have
/// the middles of the rim's edges on the circle too: nothing is meshed
/// finer, the report names no finer faces, and the caps of the finished
/// mesh are within the limit. Breaks when the triangles decide again
/// (935 cells more for the same areas within the limit when this test
/// was written, 22,055 against 21,120; the mesh has 22,433 cells since
/// the inner points stand closer to the wall), or when the
/// forecast is off the finished mesh (the build then ends with "remeshed
/// area of patch ... differs"). The unit test of the forecast holds its
/// sum on a flat fan; this one holds it against the cells of a build.
#[test]
fn a_cap_is_judged_by_the_faces_its_cells_will_have() {
    let (s, report) = summary("tube_in_block");
    let again = &report["scaffold"]["build"]["wall_tolerance"];
    assert!(again.is_null(), "{again}");
    for cap in ["water_inlet", "water_outlet"] {
        let area = 1e6 * patch(&s, cap)["area"].as_f64().unwrap();
        let error = area / (64.0 * PI) - 1.0;
        assert!(error < -2e-4 && error > -1.2e-3, "{cap}: {error}");
    }
    assert!(s["cells"].as_u64().unwrap() < 22_900, "{}", s["cells"]);
}

/// Invariant (MD-14): only the faces of the zone or patch that misses its
/// measure are meshed finer, and the settings a build writes keep those
/// tolerances by name (`advanced.tolerance_of`), so that a build from
/// them gives the same mesh without trying again. The pin in its block
/// asks for its own faces at half the tolerance: the report and the
/// written settings name the pin alone with it, and the tolerance of the
/// whole surface stays as chosen. A second build from the written
/// settings has the same cells and zone volumes, tightens nothing and
/// writes the same table. Breaks when a retry tightens the tolerance of
/// all faces again (the table is empty then), when the settings lose the
/// table (the second build would try again), or when a named zone is
/// tightened further on every build from its own settings. The surface
/// tests of the remesh hold where the triangles go; this one holds the
/// way from a zone's name to its faces and back into the settings.
#[test]
fn only_what_asks_is_meshed_finer_and_the_settings_keep_it_by_name() {
    let (first, report, written) = summary_with("round_pin_in_hole", None);
    let again = &report["scaffold"]["build"]["wall_tolerance"];
    let set = again["set"].as_f64().unwrap();
    let finer = again["finer"].as_object().unwrap();
    assert_eq!(finer.keys().collect::<Vec<_>>(), ["pin"], "{again}");
    let own = finer["pin"].as_f64().unwrap();
    assert!(own > 0.45 * set && own < 0.55 * set, "{again}");
    assert_eq!(again["used"], own, "{again}");
    assert!(
        again["why"].as_str().unwrap().contains("the faces of pin"),
        "{again}"
    );
    let advanced = &written["advanced"];
    assert_eq!(advanced["tolerance"], set, "{advanced}");
    assert_eq!(advanced["tolerance_of"], json!({"pin": own}), "{advanced}");

    let (second, report, rewritten) = summary_with("round_pin_in_hole", Some(written.clone()));
    assert!(
        report["scaffold"]["build"]["wall_tolerance"].is_null(),
        "{report:#}"
    );
    assert_eq!(second["cells"], first["cells"]);
    assert_eq!(zones(&second), zones(&first));
    assert_eq!(rewritten["advanced"], written["advanced"]);
}

/// Invariant (MD-06, MD-10, MD-19): a ball valve is meshed open and shut.
/// Open, the water is one zone through body and ball, and body and ball
/// touch on the whole sphere less the two ends of the bore. Shut, the
/// water is two zones that end at the ball (`water`, `water_2`), the bore
/// of the ball is a closed zone of its own between ball and body
/// (`space_3`), and body and ball touch on the sphere less four caps.
/// Breaks when a contact that covers a whole sphere but for holes is not
/// meshed, when the fluid's wall layers do not close round the rim where
/// bore and sphere meet, or when a space without caps is lost. The fast
/// test of the sphere has no fluid.
#[test]
#[ignore = "full run: a ball valve, open and shut (about 1 minute)"]
fn a_ball_valve_is_meshed_open_and_shut() {
    let pi = std::f64::consts::PI;
    let cap = 2.0 * pi * 8.0 * (8.0 - 55f64.sqrt());
    let (body, ball) = (14723.200510, 1708.569473);
    let (s, _) = summary("ball_valve");
    check_cad_zones(
        &s,
        &[
            ("body", "solid", body),
            ("ball", "solid", ball),
            ("water", "fluid", 848.230016),
        ],
        3e-3,
    );
    check_cad_contact(&s, "body", "ball", 256.0 * pi - 2.0 * cap, 3e-3);
    let (s, _) = summary("ball_valve_closed");
    let half = 412.138909 / 2.0;
    check_cad_zones(
        &s,
        &[
            ("body", "solid", body),
            ("ball", "solid", ball),
            ("water", "fluid", half),
            ("water_2", "fluid", half),
            ("space_3", "fluid", 2144.660585 - ball),
        ],
        3e-3,
    );
    check_cad_contact(&s, "body", "ball", 256.0 * pi - 4.0 * cap, 3e-3);
    for water in ["water", "water_2"] {
        check_cad_contact(&s, "ball", water, cap, 5e-3);
    }
    assert!(contact(&s, "water", "water_2").is_none());
    assert!(contact(&s, "water", "space_3").is_none());
}

/// Invariant (MD-06, MD-10, MD-24): a tube with three fins across a duct
/// is seven zones, two of them fluids that never meet (the air round
/// tube and fins, the water in the tube), and the thin fins are swept
/// prisms between polyhedral neighbours. Every fin touches the tube over
/// its bore (2π · 8 · 1.5 mm²), and the tube passes through both walls of
/// the duct. Breaks when thin discs on a tube lose their contact or
/// their volume, when the air between fins 8.5 mm apart is not closed
/// round them, or when a swept disc with a polyhedral tube inside it and
/// a fluid on its three other sides takes the build down. The plates of
/// the heat exchanger are swept too, but only in a run of three minutes.
#[test]
#[ignore = "full run: a finned tube across a duct, fins swept (about 1 minute)"]
fn a_finned_tube_across_a_duct_has_swept_fins_between_two_fluids() {
    let fins = ["fin_1", "fin_2", "fin_3"];
    let (s, report, _) = summary_with("finned_tube", Some(with_swept(json!({}), &fins)));
    check_cad_zones(
        &s,
        &[
            ("duct", "solid", 29033.628421),
            ("tube", "solid", 5277.875658),
            ("fin_1", "solid", 758.694626),
            ("fin_2", "solid", 758.694626),
            ("fin_3", "solid", 758.694626),
            ("air", "fluid", 78637.191210),
            ("water", "fluid", 6785.840132),
        ],
        2e-3,
    );
    for fin in fins {
        let bore = 2.0 * std::f64::consts::PI * 8.0 * 1.5;
        check_cad_contact(&s, "tube", fin, bore, 2e-3);
        assert!(contact(&s, fin, "air").is_some());
        assert!(contact(&s, fin, "water").is_none());
        let (swept, why) = swept_row(&report, fin);
        assert!(swept, "{fin}: {why}");
    }
    assert!(contact(&s, "air", "water").is_none());
    assert!(contact(&s, "duct", "tube").is_some());
}

/// Invariant (MD-06, MD-21, MD-24): two tubes with their own fluids
/// through one block give five zones with the default settings, the two
/// fluids never meet, and both tube walls can be swept at once.
#[test]
#[ignore = "full run: two tubes in a block, polyhedral and swept (about 1 minute)"]
fn two_tubes_in_a_block_carry_two_fluids_that_never_meet() {
    let zones_wanted = [
        ("block", "solid", 72000.0 - 5120.0 * PI),
        ("tube_hot", "solid", 1120.0 * PI),
        ("tube_cold", "solid", 1120.0 * PI),
        ("hot", "fluid", 1440.0 * PI),
        ("cold", "fluid", 1440.0 * PI),
    ];
    for swept in [&[][..], &["tube_hot", "tube_cold"][..]] {
        let (s, report, _) = summary_with("two_tubes_in_block", Some(with_swept(json!({}), swept)));
        check_round_zones(&s, &zones_wanted);
        check_round_contact(&s, "block", "tube_hot", 640.0 * PI);
        check_round_contact(&s, "block", "tube_cold", 640.0 * PI);
        check_round_contact(&s, "tube_hot", "hot", 480.0 * PI);
        check_round_contact(&s, "tube_cold", "cold", 480.0 * PI);
        assert!(contact(&s, "hot", "cold").is_none());
        for body in swept {
            assert!(swept_row(&report, body).0, "{body}");
        }
    }
}

/// Invariant (MD-24): a solid that is thick along its sweep gets rows no
/// taller than its rim edges ask for, and what stands on its sides gets
/// faces of a fit shape with them. The block of the two tubes swept along
/// its bores (40 mm, rim edges of 0.8 mm at the bores) has over twenty
/// rows, the two tube walls swept from its sides have no inner face above
/// 70 degrees, the five zones keep their volumes and contacts, and no
/// face is inverted. Breaks when the three rows of a thin plate are built
/// along the block: its sides then carry quadrilaterals of 13 mm by
/// 0.8 mm, each tube has 2,616 inner faces above 70 degrees, the mesh
/// 80,164 cells and, read by FoehnCraft, 56,005 such faces in place of
/// 81. The surface test of the rows holds their number; this one holds
/// what the neighbours gain.
#[test]
fn a_block_swept_along_its_bores_has_rows_that_fit_its_rim_edges() {
    let swept = ["block", "tube_hot", "tube_cold"];
    let (s, report, _) = summary_with("two_tubes_in_block", Some(with_swept(json!({}), &swept)));
    check_round_zones(
        &s,
        &[
            ("block", "solid", 72000.0 - 5120.0 * PI),
            ("tube_hot", "solid", 1120.0 * PI),
            ("tube_cold", "solid", 1120.0 * PI),
            ("hot", "fluid", 1440.0 * PI),
            ("cold", "fluid", 1440.0 * PI),
        ],
    );
    check_round_contact(&s, "block", "tube_hot", 640.0 * PI);
    check_round_contact(&s, "tube_cold", "cold", 480.0 * PI);
    let surfaces = report["scaffold"]["build"]["swept_surfaces"]
        .as_array()
        .unwrap();
    let rows = |body: &str| {
        let row = surfaces.iter().find(|x| x["body"] == body).unwrap();
        assert_eq!(row["swept"], true, "{row}");
        row["layers"].as_u64().unwrap()
    };
    assert!(rows("block") > 20, "{surfaces:?}");
    assert_eq!((rows("tube_hot"), rows("tube_cold")), (3, 3));
    for cells in report["swept_cells"].as_array().unwrap() {
        assert_eq!(cells["inner_faces_above_70"], 0, "{cells}");
    }
    assert!(s["cells"].as_u64().unwrap() < 60_000, "{}", s["cells"]);
}

/// Invariant (MD-06, MD-13, MD-26): `domains.regions` in the settings
/// gives a body of a STEP file its kind and material by its name, a
/// pattern with `*` gives them to every body it fits, and the exact name
/// goes before the pattern; a body made a fluid grows wall layers on its
/// own walls and on its side of a contact with a solid. The settings a
/// build writes out list every region with its kind and material, and
/// read back they give the same zones. Breaks when the list is ignored,
/// when the pattern overrides the exact name, when the layers still
/// follow the kind of the file, or when the written list leaves a body
/// out. The other tests take kinds and materials from the file only.
#[test]
fn kind_and_material_of_a_body_come_from_the_list_in_the_settings() {
    let list = json!({"domains": {"regions": [
        {"name": "*", "material": "steel"},
        {"name": "left", "kind": "fluid", "material": "water"},
    ]}});
    let (s, report, written) = summary_with("two_blocks", Some(list));
    check_zones(&s, &[("left", "fluid", 1.0), ("right", "solid", 1.0)]);
    let materials: Vec<&str> = s["zones"]
        .as_array()
        .unwrap()
        .iter()
        .map(|z| z["material"].as_str().unwrap_or("none"))
        .collect();
    assert_eq!(materials, ["water", "steel"], "{s}");
    let layered: Vec<(&str, bool)> = report["patches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| (p["name"].as_str().unwrap(), p["layered"] == true))
        .collect();
    for (name, grows) in &layered {
        assert_eq!(*grows, name.starts_with("left_"), "{name}: {layered:?}");
    }
    assert_eq!(
        written["domains"],
        json!({
            "regions": [
                {"name": "left", "kind": "fluid", "material": "water"},
                {"name": "right", "kind": "solid", "material": "steel"},
            ],
            "interface": "internal",
        })
    );
    // the written list is the list of a new run, here with the contact as
    // two interface patches
    let mut again = json!({"domains": written["domains"]});
    again["domains"]["interface"] = json!("patches");
    let (s, _, _) = summary_with("two_blocks", Some(again));
    check_zones(&s, &[("left", "fluid", 1.0), ("right", "solid", 1.0)]);
    for name in ["left_to_right", "right_to_left"] {
        let p = patch(&s, name);
        assert_eq!(p["role"], "interface", "{p}");
        assert!((p["area"].as_f64().unwrap() - 1.0).abs() < 1e-9, "{p}");
    }
}

/// Invariant (BC-01, MD-06): a patch map made with the patch tools on an
/// assembly names its outer boundary in place of the names from the
/// bodies, so a body that the settings make a fluid gets its inlet. The
/// map is made on the start mesh of the outer boundary only (the contact
/// between the bodies is no part of it). Breaks when an assembly ignores
/// the map, or when the patch tools number the facets of the start mesh
/// in another way than the build does (the inlet then lands on other
/// facets, or the map is refused). No other test gives an assembly a
/// patch map.
#[test]
fn a_patch_map_names_the_outer_boundary_of_an_assembly() {
    let dir = std::env::temp_dir().join(format!("kofl-assembly-map-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let model = format!(
        "{}/../../test-fixtures/step-assemblies/two_blocks.step",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::copy(&model, dir.join("two_blocks.step")).unwrap();
    let kofl = |args: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_kofl"))
            .current_dir(&dir)
            .env_remove("KOFL_JOURNAL")
            .args(args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{args:?}: {}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
    };
    let write = |name: &str, v: Value| std::fs::write(dir.join(name), v.to_string()).unwrap();
    write(
        "init.json",
        json!({"surface": "two_blocks.step", "output": "p0.json"}),
    );
    write(
        "inlet.json",
        json!({"surface": "two_blocks.step", "patches": "p0.json", "output": "p1.json",
            "name": "inlet", "role": "inlet", "point": [0, 0, 0], "normal": [1, 0, 0]}),
    );
    write(
        "settings.json",
        json!({"domains": {"regions": [{"name": "left", "kind": "fluid"}]}}),
    );
    kofl(&["call", "patch.init", "--input", "init.json"]);
    kofl(&["call", "patch.select_plane", "--input", "inlet.json"]);
    kofl(&[
        "mesh",
        "two_blocks.step",
        "out",
        "--patches",
        "p1.json",
        "--settings",
        "settings.json",
    ]);
    let s = read(dir.join("out/mesh-evidence.json"))["summary"].clone();
    let _ = std::fs::remove_dir_all(&dir);
    check_zones(&s, &[("left", "fluid", 1.0), ("right", "solid", 1.0)]);
    for (name, role, area) in [
        ("inlet", "inlet", 1.0),
        ("left_wall", "wall", 4.0),
        ("right_wall", "wall", 5.0),
    ] {
        let p = patch(&s, name);
        assert_eq!(p["role"], role, "{p}");
        assert!((p["area"].as_f64().unwrap() - area).abs() < 1e-9, "{p}");
    }
    assert_eq!(s["patches"].as_array().unwrap().len(), 3, "{s}");
    assert_eq!(
        (s["inverted_faces"].clone(), s["tangled_cells"].clone()),
        (json!(0), json!(0))
    );
}

/// Invariant (MD-06, MD-10, MD-13, MD-14, MD-21): the shell and tube heat
/// exchanger of the fixtures (13 solids, caps on its four nozzles) is
/// one mesh of 15 zones: seven tubes, housing, two tube sheets, three
/// baffles, and the fluids `water` (tube side with both headers) and
/// `air` (shell side), every zone with the material of the settings
/// list, joined by 63 contacts, without an inverted face or a tangled
/// cell, and with the four caps as inlets and outlets. Run coarse (5.5 mm
/// cells), so the build fits a machine with 16 GB. Breaks when the
/// curved outside of a solid is refused as a folded wall without layers
/// (it failed that way before closed pieces that never move were left
/// out of that check), when a contact on a cylinder is lost or doubled,
/// or when a fluid leaks through a tube sheet. The small assemblies have
/// flat faces only and no body inside another.
#[test]
#[ignore = "full run: the heat exchanger assembly (about 3 minutes, 4 GB)"]
fn the_heat_exchanger_is_one_mesh_of_fifteen_zones() {
    heat_exchanger(None);
}

/// Invariant (MD-24): the same heat exchanger with swept prisms asked for
/// its tubes, tube sheets and baffles is the same mesh of 15 zones and 63
/// contacts with the same volumes, and its report says for each of the
/// twelve solids what became of it: swept, with three cells across over
/// every point of its start end (the outside of a tube wall, which is a
/// ring; a flat face of a plate, with a hole for every tube), or given
/// back to the polyhedral cells with the reason. All seven tube walls
/// are swept. Breaks when the tetrahedral scaffold does not keep the
/// bore of a tube as the image of its outside (the tube is given back,
/// or the build does not end), when a swept solid does not join the
/// solids that pass through it or the fluids on its two ends (a contact
/// is missing), when a first layer cell of a fluid on a curved end is
/// not judged with its wall faces as the one polygon they become (the
/// hand-off refuses the mesh), or when a solid is left out of the
/// report. The duct of the small assemblies has plates without holes
/// and no tube.
#[test]
#[ignore = "full run: the heat exchanger with swept tube walls and plates (about 3 minutes, 4 GB)"]
fn the_heat_exchanger_takes_swept_prisms_in_its_tube_walls_and_plates() {
    let report = heat_exchanger(Some("thin_prisms"));
    let surfaces = report["scaffold"]["build"]["swept_surfaces"]
        .as_array()
        .unwrap();
    assert_eq!(surfaces.len(), 12, "{surfaces:?}");
    let cells = report["swept_cells"].as_array().unwrap();
    let name = |v: &Value| v["body"].as_str().unwrap().to_string();
    let tube = |v: &Value| name(v).starts_with("tube_") && !name(v).starts_with("tube_sheet_");
    let swept: Vec<&Value> = surfaces.iter().filter(|x| x["swept"] == true).collect();
    assert!(
        !swept.is_empty() && swept.len() == cells.len(),
        "{surfaces:?}"
    );
    for (surface, row) in swept.iter().zip(cells) {
        assert_eq!(surface["body"], row["region"]);
        let count = |v: &Value| v.as_u64().unwrap();
        // a face with holes has `1 - holes + (triangles + rim edges) / 2`
        // points: the outside of a tube is a ring (one hole), a tube
        // sheet holds all seven tubes, a baffle some
        let disc = 1 + (count(&surface["start_triangles"]) + count(&surface["rim_edges"])) / 2;
        // without the cells of the columns that were cut into sectors
        let cells = count(&row["cells"]) - count(&row["cells_from_cuts"]);
        assert_eq!(cells % 3, 0, "{row}");
        let holes = disc - cells / 3;
        if tube(surface) {
            assert_eq!(holes, 1, "{row} {surface}");
            // steep faces between its own cells only at the columns that
            // were cut into sectors
            let steep = count(&row["inner_faces_above_70"]);
            assert!(steep <= count(&row["cells_from_cuts"]), "{row}");
            // outside 10.5 mm, bore 7.5 mm, 0.35 of the way: 9.45 / 10.5
            let along = surface["start_edges"]["along_axis"].as_f64().unwrap();
            assert!((along - 0.9).abs() < 1e-9, "{surface}");
        } else if name(surface).starts_with("tube_sheet_") {
            assert_eq!(holes, 7, "{row} {surface}");
        } else {
            assert!((1..=7).contains(&holes), "{row} {surface}");
        }
    }
    assert_eq!(swept.iter().filter(|x| tube(x)).count(), 7, "{surfaces:?}");
    let left: Vec<&Value> = surfaces.iter().filter(|x| x["swept"] == false).collect();
    assert!(
        left.iter().all(|x| x["why"]
            .as_str()
            .is_some_and(|w| w.contains("polyhedral cells"))),
        "{left:?}"
    );
    // the wall corners stay on the exact faces: no cell sent them back
    assert!(
        report["wall_corners"]["given_up"].is_null(),
        "{}",
        report["wall_corners"]
    );
}

/// The heat exchanger meshed coarse, with `mesher` for its tubes, tube
/// sheets and baffles when given, after the checks both runs must pass;
/// answers the report.
fn heat_exchanger(mesher: Option<&str>) -> Value {
    let mut settings = json!({
        "size": {"min": 0.0015, "max": 0.0055},
        // at these coarse sizes the cells of a tube wall hold 0.9 % less
        // than the tube (MD-14); a tighter limit meshes the surface finer
        "advanced": {"tolerance": 0.00027, "max_wall_deviation": 0.0006,
            "max_relative_geometry_error": 0.012},
        "domains": {"regions": [
            {"name": "tube_*", "material": "copper"},
            {"name": "tube_sheet_*", "material": "steel"},
            {"name": "baffle_*", "material": "steel"},
            {"name": "housing", "material": "steel"},
            {"name": "water", "material": "water"},
            {"name": "air", "material": "air"},
        ]},
    });
    if let Some(m) = mesher {
        // the tubes, the tube sheets and the baffles
        let rows = settings["domains"]["regions"].as_array_mut().unwrap();
        for row in rows.iter_mut().take(3) {
            row["mesher"] = json!(m);
        }
    }
    let (s, report, _) = summary_with(
        "heat-exchanger/SHELL_TUBE_HX_closed_fluid_domains.step",
        Some(settings),
    );
    let zones: Vec<(String, String, String, f64)> = s["zones"]
        .as_array()
        .unwrap()
        .iter()
        .map(|z| {
            let text = |k: &str| z[k].as_str().unwrap_or("none").to_string();
            (
                text("name"),
                text("kind"),
                text("material"),
                z["volume"].as_f64().unwrap(),
            )
        })
        .collect();
    assert_eq!(zones.len(), 15, "{zones:?}");
    for (name, kind, material, volume) in &zones {
        // the exact volumes: the spaces as `domain.bodies` measures them,
        // a tube from its radii (7.5 and 10.5 mm) and length (300 mm)
        let (k, m, exact) = match name.as_str() {
            "water" => ("fluid", "water", Some(1.467e-3)),
            "air" => ("fluid", "air", Some(1.170e-3)),
            n if n.starts_with("tube_sheet_") => ("solid", "steel", None),
            n if n.starts_with("tube_") => ("solid", "copper", Some(5.0894e-5)),
            _ => ("solid", "steel", None),
        };
        assert_eq!((kind.as_str(), material.as_str()), (k, m), "{name}");
        if let Some(v) = exact {
            assert!(
                (volume / v - 1.0).abs() < 0.015,
                "{name}: {volume}, not {v}"
            );
        }
    }
    assert_eq!(
        zones.iter().filter(|z| z.2 == "copper").count(),
        7,
        "{zones:?}"
    );
    assert_eq!(s["contacts"].as_array().unwrap().len(), 63, "{s}");
    for (name, role) in [
        ("water_inlet", "inlet"),
        ("water_outlet", "outlet"),
        ("air_inlet", "inlet"),
        ("air_outlet", "outlet"),
        ("housing_wall", "wall"),
    ] {
        assert_eq!(patch(&s, name)["role"], role, "{name}");
    }
    assert_eq!(s["patches"].as_array().unwrap().len(), 5, "{s}");
    report
}

/// Invariant (UX-01): settings that do not go with the bodies of a STEP
/// file are refused with what to do, before anything is meshed: a name in
/// `domains.regions` that no body has (the answer lists the names there
/// are), a point or contacts (the bodies and their shared faces are known
/// from the file), the sweep fill, a mesher that does not fit the kind
/// of its region, and a tolerance of its own for a name that is no zone
/// and no patch, or above that of the whole surface. Breaks when a build
/// quietly ignores
/// a misspelt name and meshes the body with the file's kind, or meshes
/// all bodies as one region with `auto`; no other test gives such
/// settings with an assembly.
#[test]
fn settings_that_do_not_fit_an_assembly_are_refused() {
    let refused = |settings: Value, words: &str| {
        let (ok, e, dir) = mesh("two_blocks", Some(settings));
        let _ = std::fs::remove_dir_all(&dir);
        assert!(!ok, "{e:#}");
        let message = e["error"]["message"].as_str().unwrap_or_default();
        assert!(message.contains(words), "{words}: {e:#}");
    };
    refused(
        json!({"domains": {"regions": [{"name": "lef", "kind": "fluid"}]}}),
        "no body or space named \"lef\"; it has: left, right",
    );
    refused(
        json!({"domains": {"regions": [{"name": "left", "kind": "fluid", "point": [0.5, 0.5, 0.5]}]}}),
        "leave point out",
    );
    refused(
        json!({"domains": {
            "regions": [{"name": "left", "kind": "fluid"}],
            "contacts": [{"shape": "plane", "polygon": [[1, -1, -1], [1, 2, -1], [1, 2, 2], [1, -1, 2]]}],
        }}),
        "leave contacts out",
    );
    refused(
        json!({"mesher": {"default": "auto"}}),
        "mesher.default auto with a STEP file of several bodies",
    );
    refused(
        json!({"domains": {"regions": [{"name": "left", "kind": "fluid", "mesher": "thin_prisms"}]}}),
        "domains.regions, left: the mesher does not fit the kind",
    );
    refused(
        json!({"advanced": {"tolerance_of": {"lef": 1e-9}}}),
        "advanced.tolerance_of names lef, which is no zone (left, right) and no patch (",
    );
    refused(
        json!({"advanced": {"tolerance": 1e-3, "tolerance_of": {"left": 2e-3}}}),
        "advanced.tolerance_of.left (0.002) is above the tolerance of the whole surface (0.001)",
    );
}
