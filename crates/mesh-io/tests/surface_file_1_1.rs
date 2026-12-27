//! Surface file 1.1 (feature lines, FE-07): written here, read back.

use mesh_core::units::Units;
use mesh_io::surface_file::{self, FeatureLines};

const FILE: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.vtkhdf");

fn written(file: &surface_file::SurfaceFile) -> Vec<u8> {
    let mut out = Vec::new();
    surface_file::write(file, "test", &mut out).unwrap();
    out
}

/// Keep rule (FE-07). Invariant: a surface file written by KoflCraft
/// reads back as it was given: MurmelCraft's own 1.0 file stays 1.0 with
/// the same points, facets, patches, colours and source; with feature
/// lines it becomes 1.1 and the lines, their classes, origins, reasons
/// and the two JSON texts (also a long one and an empty one) return
/// unchanged, while the facets keep their patches behind the line cells.
/// Breaks when the writer and the reader disagree on the cell order
/// (lines first), on a variable-length string or on a small integer type.
#[test]
fn a_surface_file_with_feature_lines_round_trips() {
    let original = surface_file::read(FILE).unwrap();
    assert!(original.features.is_none());
    let again = surface_file::read(&written(&original)).unwrap();
    assert_eq!(again.format_version, "1.0");
    assert_eq!(again.points, original.points);
    assert_eq!(again.triangles, original.triangles);
    assert_eq!(again.facet_patch, original.facet_patch);
    assert_eq!(again.patches, original.patches);
    assert_eq!(again.patch_colors, original.patch_colors);
    assert_eq!(again.stl_sha256, original.stl_sha256);
    assert_eq!(again.writer_version, original.writer_version);

    let t = original.triangles[0];
    let lines = FeatureLines {
        lines: vec![vec![t[0], t[1], t[2], t[0]], vec![t[1], t[2]]],
        class: vec![1, 2],
        origin: vec![0, 1],
        reason: vec![3, 20],
        settings: format!("{{\"note\": \"{}\"}}", "ä".repeat(5000)),
        small_features: String::new(),
    };
    let mut with = original.clone();
    with.features = Some(lines.clone());
    let again = surface_file::read(&written(&with)).unwrap();
    assert_eq!(again.format_version, "1.1");
    assert_eq!(again.features, Some(lines));
    assert_eq!(again.facet_patch, original.facet_patch);
    assert_eq!(again.triangles, original.triangles);
    assert_eq!(again.patches, original.patches);
}

/// Keep rule (FE-07). Invariant: the writer refuses a line through a
/// point the surface does not have and class arrays that do not match
/// the lines, so no file is written whose marks would sit on other lines.
#[test]
fn broken_feature_lines_are_refused() {
    let original = surface_file::read(FILE).unwrap();
    let mut bad = original.clone();
    bad.features = Some(FeatureLines {
        lines: vec![vec![0, original.points.len()]],
        class: vec![1],
        origin: vec![0],
        reason: vec![3],
        ..Default::default()
    });
    let mut out = Vec::new();
    assert!(surface_file::write(&bad, "test", &mut out).is_err());
    bad.features = Some(FeatureLines {
        lines: vec![vec![0, 1]],
        class: vec![1, 1],
        origin: vec![0],
        reason: vec![3],
        ..Default::default()
    });
    let mut out = Vec::new();
    assert!(surface_file::write(&bad, "test", &mut out).is_err());
}

/// Keep rule (GEO-07). Invariant: a surface file says the unit of its
/// points and gives it back; a file that does not say one leaves it open
/// (then the default of an STL holds), and a unit KoflCraft does not know
/// is refused by name instead of being passed over.
/// Breaks if the attribute is written under another name than it is read,
/// or an unknown unit is read as none (a mesh of the wrong size).
#[test]
fn a_surface_file_says_its_length_unit() {
    let mut file = surface_file::read(FILE).unwrap();
    assert_eq!(file.units, None);
    for unit in [Units::Millimetres, Units::Metres, Units::Inches] {
        file.units = Some(unit);
        let again = surface_file::read(&written(&file)).unwrap();
        assert_eq!(again.units, Some(unit));
        assert_eq!(again.points, file.points);
    }
    file.units = Some(Units::Inches);
    let mut bytes = written(&file);
    let name = b"length_unit";
    let at = bytes.windows(name.len()).position(|w| w == name).unwrap();
    let value = at + bytes[at..].windows(2).position(|w| w == b"in").unwrap();
    bytes[value..value + 2].copy_from_slice(b"ft");
    let e = surface_file::read(&bytes).unwrap_err();
    assert!(e.0.contains("ft"), "{}", e.0);
}
