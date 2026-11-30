//! Closed STL import (ASCII and binary, patch names, the shell checks)
//! that every `kofl mesh` build starts from.

use koflcraft::geometry::{AxisAlignedBox, Vec3};
use koflcraft::surface_geometry::{ClosedSurface, StlOptions, SurfaceError, import_closed_stl};

const UNIT_BOX: &[u8] = include_bytes!("../test-fixtures/unit-box.stl");
const PATCHES: [&str; 6] = [
    "west inlet",
    "east outlet",
    "south wall",
    "north wall",
    "floor",
    "ceiling",
];

fn import(bytes: &[u8]) -> Result<ClosedSurface, SurfaceError> {
    import_closed_stl(bytes, StlOptions::default())
}

#[test]
fn the_unit_box_imports_with_its_solid_names() {
    let surface = import(UNIT_BOX).unwrap();
    let bounds = AxisAlignedBox::new(Vec3::ZERO, Vec3::new(1.0, 1.0, 1.0)).unwrap();
    assert_eq!(surface.bounds(), bounds);
    assert_eq!(surface.vertices().len(), 8);
    assert_eq!(surface.facets().len(), 12);
    assert_eq!(surface.patch_names(), PATCHES);
    assert!((surface.volume() - 1.0).abs() < 1e-12);
}

#[test]
fn binary_detection_and_explicit_patches_preserve_coplanar_labels() {
    let ascii = import(UNIT_BOX).unwrap();
    let bytes = binary(&triangle_points(&ascii));
    let unnamed = import(&bytes).unwrap();
    assert_eq!(unnamed.patch_names(), ["surface"]);
    let mut names: Vec<_> = ascii
        .facets()
        .iter()
        .map(|facet| ascii.patch_names()[facet.triangle.patch.0].clone())
        .collect();
    names[0] = "lower inlet".to_owned();
    names[1] = "upper inlet".to_owned();
    let surface = import_closed_stl(
        &bytes,
        StlOptions {
            facet_patches: Some(&names),
            facet_limit: None,
        },
    )
    .unwrap();
    assert_eq!(&surface.patch_names()[..2], ["lower inlet", "upper inlet"]);
    assert_ne!(
        surface.facets()[0].triangle.patch,
        surface.facets()[1].triangle.patch
    );
}

#[test]
fn invalid_stl_shells_are_rejected() {
    let surface = import(UNIT_BOX).unwrap();
    let triangles = triangle_points(&surface);
    let parse = |triangles: &[[Vec3; 3]]| import(&binary(triangles));
    assert!(matches!(
        parse(&triangles[1..]),
        Err(SurfaceError::OpenEdge { .. })
    ));
    let mut modified = triangles.clone();
    modified[0].swap(1, 2);
    assert!(matches!(
        parse(&modified),
        Err(SurfaceError::WindingOrNonManifold { .. })
    ));
    let mut modified = triangles.clone();
    for triangle in &mut modified {
        triangle.swap(1, 2);
    }
    assert_eq!(parse(&modified), Err(SurfaceError::InvalidVolume));
    let mut modified = triangles.clone();
    modified[0][1] = modified[0][0];
    assert_eq!(parse(&modified), Err(SurfaceError::DegenerateFacet(0)));
    let mut modified = triangles.clone();
    modified.push(modified[0]);
    assert_eq!(parse(&modified), Err(SurfaceError::DuplicateFacet(12)));
    let mut modified = triangles.clone();
    for point in modified.iter_mut().flatten() {
        if *point == Vec3::new(1.0, 1.0, 1.0) {
            *point = Vec3::new(0.75, 0.75, 0.75);
        }
    }
    // a dented box is closed, not convex, and imports
    assert!(parse(&modified).is_ok());
    let bytes = binary(&triangles);
    assert!(matches!(
        import(&bytes[..bytes.len() - 1]),
        Err(SurfaceError::InvalidStl { .. })
    ));
    assert_eq!(
        import_closed_stl(
            &bytes,
            StlOptions {
                facet_patches: Some(&[]),
                facet_limit: None
            }
        ),
        Err(SurfaceError::PatchCount {
            facets: 12,
            names: 0
        })
    );
    assert_eq!(
        import_closed_stl(
            &bytes,
            StlOptions {
                facet_patches: None,
                facet_limit: Some(11)
            }
        ),
        Err(SurfaceError::FacetLimit { limit: 11 })
    );
}

fn triangle_points(surface: &ClosedSurface) -> Vec<[Vec3; 3]> {
    surface
        .facets()
        .iter()
        .map(|facet| facet.triangle.vertices.map(|id| surface.vertices()[id]))
        .collect()
}

fn binary(triangles: &[[Vec3; 3]]) -> Vec<u8> {
    let mut bytes = vec![0; 80];
    // A header starting with "solid" still has binary records.
    bytes[..5].copy_from_slice(b"solid");
    bytes.extend(u32::try_from(triangles.len()).unwrap().to_le_bytes());
    for points in triangles {
        bytes.extend([0; 12]);
        for &Vec3 { x, y, z } in points {
            for coordinate in [x, y, z] {
                bytes.extend((coordinate as f32).to_le_bytes());
            }
        }
        bytes.extend([0; 2]);
    }
    bytes
}
