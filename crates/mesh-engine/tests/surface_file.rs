//! MurmelCraft's surface file as the input of the patch tools and ducts:
//! the T-junction half model fixture, written by MurmelCraft itself
//! (`test-fixtures/tjunction/README.md`).

use mesh_engine::patches::{PatchRole, PatchSurface};
use mesh_engine::surface;

const STL: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.stl");
const FILE: &[u8] = include_bytes!("../../../test-fixtures/tjunction/tjunction.vtkhdf");

/// Keep rule (SW-18). Invariant: the surface file MurmelCraft wrote from
/// the STL gives exactly the shell the STL gives (same vertices in the
/// same order, same facets and patches), names the STL by its SHA-256 and
/// carries the patch map `patch.init` makes from the STL's solid names.
/// Breaks when the reader drops, reorders or re-welds a facet, misreads a
/// variable-length string or the digest. It is the contract test of the
/// format shared with MurmelCraft (no other test reads a file MurmelCraft
/// wrote).
#[test]
fn murmelcraft_surface_file_equals_its_stl() {
    assert!(surface::is_surface_file(FILE) && !surface::is_surface_file(STL));
    let (from_stl, stl_digest) = surface::import_closed(STL, None).unwrap();
    let (from_file, file_digest) = surface::import_closed(FILE, None).unwrap();
    assert_eq!(from_file, from_stl);
    assert_eq!(file_digest, stl_digest);
    let file = surface::read_surface_file(FILE).unwrap();
    assert_eq!(file.format_version, "1.0");
    assert_eq!(file.stl_name.as_deref(), Some("tjunction.stl"));
    let map = surface::embedded_patch_map(FILE).unwrap().unwrap();
    let from_names = PatchSurface::import(STL, None).unwrap().initial_map();
    assert_eq!(map, from_names);
    let roles: Vec<(&str, PatchRole)> = map
        .patches
        .iter()
        .map(|p| (p.name.as_str(), p.role))
        .collect();
    assert_eq!(
        roles,
        [
            ("walls", PatchRole::Wall),
            ("symmetry", PatchRole::Symmetry),
            ("main_inlet", PatchRole::Inlet),
            ("outlet", PatchRole::Outlet),
            ("branch_inlet", PatchRole::Inlet),
        ]
    );
    assert!(surface::embedded_patch_map(STL).unwrap().is_none());
}

/// Keep rule (SW-18). Invariant: a truncated or damaged surface file is
/// refused with a message that tells the person to save it again, and no
/// byte flip panics the reader. Breaks when a declared length or address
/// is trusted before it is checked against the file (SW-17).
#[test]
fn broken_surface_files_are_refused() {
    for cut in [0, 8, 64, FILE.len() / 3, FILE.len() / 2, FILE.len() - 1] {
        let e = surface::read_surface_file(&FILE[..cut]).unwrap_err();
        assert!(
            e.message.contains("MurmelCraft") || e.message.contains("HDF5"),
            "cut at {cut}: {}",
            e.message
        );
    }
    for i in (0..FILE.len()).step_by(7) {
        let mut b = FILE.to_vec();
        b[i] ^= 0xa5;
        let _ = surface::import_closed(&b, None);
    }
}
