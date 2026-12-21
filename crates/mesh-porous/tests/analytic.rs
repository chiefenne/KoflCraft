//! Analytic checks of the unit cells (PS-43): numbers known in
//! closed form or by symmetry, measured on the extracted solid.

use mesh_porous::file::Generator;
use mesh_porous::honeycomb::{CellShape, Honeycomb, MM_PER_MIL, MM2_PER_IN2};
use mesh_porous::{CellRequest, Form, Formula, Frame, Tpms, TpmsType, Units, Zone, unit_cell};

fn zone(generator: Generator) -> Zone {
    Zone {
        name: "test".into(),
        frame: Frame::default(),
        generator,
    }
}

fn tpms(kind: TpmsType, form: Form) -> Zone {
    zone(Generator::Tpms(Tpms {
        kind,
        formula: None,
        cell: [1.0; 3],
        form,
    }))
}

/// Invariant: the gyroid, Schwarz P and Schwarz D networks at level 0
/// fill exactly half the cell (f(x + half a period) = -f, or a screw of
/// it, swaps solid and fluid), and the extracted solid is closed. A sign
/// slip in the network field, a cap on the wrong side, or a lost volume
/// term moves this off 0.5; no other test measures a TPMS volume. The
/// gyroid is zero at grid nodes (the origin), so triangles turned by
/// their geometric normal instead of the combinatorial one open the
/// surface here.
#[test]
fn networks_at_level_zero_fill_half_the_cell() {
    for kind in [TpmsType::Gyroid, TpmsType::SchwarzP, TpmsType::SchwarzD] {
        let cell = unit_cell(
            &tpms(kind, Form::Network { level: 0.0 }),
            Units::Mm,
            &CellRequest {
                resolution: 40,
                ..CellRequest::default()
            },
        )
        .expect("cell");
        let r = &cell.report;
        assert!(r.closed, "{kind:?}: {} open edges", r.open_edges);
        assert!(
            (r.solid_fraction - 0.5).abs() < 2e-3,
            "{kind:?}: solid fraction {}",
            r.solid_fraction
        );
    }
}

/// Invariant: a sheet's measured mean wall (solid volume over mid-surface
/// area) is the wall set, within 5 % for a thin wall, for all nine types;
/// and the mid-surface area of the thin sheet agrees with the wetted area
/// over two (two independent measurements of one area). Dropping the
/// gradient normalisation makes the wall vary with the field's slope and
/// fails this at once.
#[test]
fn sheet_walls_have_the_thickness_set() {
    for kind in TpmsType::BUILT_IN {
        let cell = unit_cell(
            &tpms(kind, Form::Sheet { wall: 0.04 }),
            Units::Mm,
            &CellRequest {
                resolution: 64,
                ..CellRequest::default()
            },
        )
        .expect("cell");
        let r = &cell.report;
        assert!(r.closed, "{kind:?}: {} open edges", r.open_edges);
        let s = r.sheet.as_ref().expect("sheet report");
        assert!(
            s.thickness_deviation.abs() < 0.05,
            "{kind:?}: mean wall {} for 0.04",
            s.mean_thickness
        );
        let half_wetted = 0.5 * r.wetted_area;
        assert!(
            (half_wetted - s.mid_surface_area).abs() < 0.03 * s.mid_surface_area,
            "{kind:?}: wetted/2 {half_wetted} vs mid surface {}",
            s.mid_surface_area
        );
    }
}

/// Invariant: the gyroid typed as a formula gives the same cell as the
/// built-in gyroid. A formula evaluated without the cell-size factor in
/// the gradient, or with X and Y swapped, changes the volume.
#[test]
fn the_typed_gyroid_is_the_built_in_gyroid() {
    let form = Form::Sheet { wall: 0.1 };
    let built_in = unit_cell(
        &tpms(TpmsType::Gyroid, form),
        Units::Mm,
        &CellRequest::default(),
    )
    .expect("cell");
    let typed = zone(Generator::Tpms(Tpms {
        kind: TpmsType::Formula,
        formula: Some(
            Formula::parse("sin(X)*cos(Y) + sin(Y)*cos(Z) + sin(Z)*cos(X)").expect("parse"),
        ),
        cell: [1.0; 3],
        form,
    }));
    let typed = unit_cell(&typed, Units::Mm, &CellRequest::default()).expect("cell");
    assert_eq!(
        built_in.surface.triangles.len(),
        typed.surface.triangles.len()
    );
    assert!((built_in.report.solid_volume - typed.report.solid_volume).abs() < 1e-12);
}

/// Invariant: a honeycomb's measured open frontal area, hydraulic
/// diameter and geometric surface area match the closed forms, for all
/// four shapes with and without fillets, and the piece is closed. A wrong
/// period (the hexagon's √3), a misplaced triangle incentre, or a fillet
/// grown twice shows here as a gap between measured and closed form.
#[test]
fn honeycombs_match_their_closed_forms() {
    for shape in CellShape::ALL {
        for fillet in [0.0, 0.15] {
            let pitch = match shape {
                CellShape::Rectangle => [1.6, 1.0],
                _ => [1.27, 1.27],
            };
            let h = Honeycomb {
                shape,
                pitch,
                wall: 0.1016,
                fillet,
            };
            let cell = unit_cell(
                &zone(Generator::Honeycomb(h)),
                Units::Mm,
                &CellRequest {
                    resolution: 128,
                    ..CellRequest::default()
                },
            )
            .expect("cell");
            let r = &cell.report;
            assert!(r.closed, "{shape:?}: {} open edges", r.open_edges);
            let c = r.honeycomb.as_ref().expect("honeycomb report");
            let rel = |a: f64, b: f64| (a - b).abs() / b;
            let what = format!("{shape:?} fillet {fillet}: {c:?}");
            assert!(
                rel(c.open_frontal_area, c.open_frontal_area_closed_form) < 3e-3,
                "{what}"
            );
            assert!(
                rel(c.hydraulic_diameter, c.hydraulic_diameter_closed_form) < 1e-2,
                "{what}"
            );
            assert!(
                rel(
                    c.geometric_surface_area,
                    c.geometric_surface_area_closed_form
                ) < 1e-2,
                "{what}"
            );
        }
    }
}

/// Invariant: the square 400/4 substrate, built from cpsi and mil as the
/// file gives them, measures an open frontal area of 0.8464 on the
/// extracted solid. This ties the unit chain (cpsi, mil) to the measured
/// geometry, which the closed-form test alone does not.
#[test]
fn the_400_4_substrate_measures_its_open_area() {
    let pitch = Honeycomb::pitch_for_area(CellShape::Square, MM2_PER_IN2 / 400.0, 1.0);
    let h = Honeycomb {
        shape: CellShape::Square,
        pitch,
        wall: 4.0 * MM_PER_MIL,
        fillet: 0.0,
    };
    let cell = unit_cell(
        &zone(Generator::Honeycomb(h)),
        Units::Mm,
        &CellRequest {
            cells: [2, 2, 1],
            resolution: 100,
            length: Some(3.0),
        },
    )
    .expect("cell");
    let c = cell.report.honeycomb.expect("honeycomb report");
    assert!((c.open_frontal_area - 0.8464).abs() < 2e-3, "{c:?}");
    assert!((c.cpsi - 400.0).abs() < 1e-9);
}
