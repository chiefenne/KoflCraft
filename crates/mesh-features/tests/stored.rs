//! The JSON stored in the surface file (HEAL-08): `feature_settings`,
//! `small_features` and `heal_log` read back to the same values, and
//! the JSON older writers stored still reads.

use mesh_features::{
    Action, FeatureSettings, Fill, HealKind, HealLog, HealLogEntry, Kind, NotCapped, Repair,
    SizeZone, SmallFeature, StoredCap, StoredSmall, ZoneShape,
};

fn round_trip<T>(value: &T) -> T
where
    T: serde::Serialize + serde::de::DeserializeOwned,
{
    let text = serde_json::to_string(value).expect("writes");
    serde_json::from_str(&text).expect("reads back")
}

fn gap() -> SmallFeature {
    SmallFeature {
        kind: Kind::ThinGap,
        size: 0.55,
        cell: 3.0,
        location: [1.0, 2.0, 3.0],
        area: 12.5,
        lines: vec![4, 7],
        triangles: vec![10, 11, 12],
        action: Action::Cap,
    }
}

/// Invariant: every stored type reads back to the value written, with
/// zones, caps, reasons and log entries. Breaks when a field is renamed
/// on one side only or a tag changes.
#[test]
fn stored_json_reads_back_to_the_same_values() {
    let settings = FeatureSettings {
        cell_size: Some(3.0),
        min_size: Some(0.18),
        min_size_zones: vec![
            SizeZone {
                shape: ZoneShape::Ball {
                    centre: [0.0, 1.0, 2.0],
                    radius: 4.0,
                },
                min_size: 0.1,
            },
            SizeZone {
                shape: ZoneShape::Box {
                    lo: [0.0; 3],
                    hi: [1.0; 3],
                },
                min_size: 0.05,
            },
        ],
        ..FeatureSettings::default()
    };
    assert_eq!(round_trip(&settings), settings);
    let text = serde_json::to_string(&settings).expect("writes");
    assert!(text.contains(r#""shape":"ball""#), "{text}");

    let small = vec![
        StoredSmall {
            number: 0,
            feature: gap(),
            by_hand: true,
            cap: Some(StoredCap {
                wall: 11,
                area: 3.5,
                removed_area: 9.0,
            }),
            not_capped: None,
        },
        StoredSmall {
            number: 1,
            feature: SmallFeature {
                action: Action::Resolve { size: 0.2 },
                ..gap()
            },
            by_hand: false,
            cap: None,
            not_capped: Some(NotCapped::Border { loops: 3 }),
        },
    ];
    assert_eq!(round_trip(&small), small);
    let text = serde_json::to_string(&small).expect("writes");
    assert!(
        text.contains(r#""action":"resolve","cell_size":0.2"#),
        "{text}"
    );
    assert!(text.contains(r#""why":"border","loops":3"#), "{text}");

    let mut log = HealLog {
        source: Some("blake3:abc".into()),
        entries: Vec::new(),
    };
    for repair in [
        Repair::Weld { tol: 1e-6 },
        Repair::FillHole { fill: Fill::Smooth },
        Repair::RepairIntersections,
    ] {
        log.push(HealLogEntry {
            step: 0,
            repair,
            item: Some(2),
            kind: Some(HealKind::ALL[0]),
            at: Some([0.5; 3]),
            bounds: Some([[0.0; 3], [1.0; 3]]),
            points: [100, 98],
            triangles: [196, 192],
            by_hand: true,
            note: String::new(),
        });
    }
    assert_eq!(
        log.entries.iter().map(|e| e.step).collect::<Vec<_>>(),
        [1, 2, 3],
        "push numbers the steps"
    );
    assert_eq!(round_trip(&log), log);
}

/// Invariant: JSON written before the zones, caps and reasons existed
/// still reads, with none of them. Breaks when a new field is required.
#[test]
fn json_of_older_writers_still_reads() {
    let settings: FeatureSettings = serde_json::from_str(
        &serde_json::to_string(&FeatureSettings::default())
            .expect("writes")
            .replace(r#","min_size_zones":[]"#, ""),
    )
    .expect("reads");
    assert!(settings.min_size_zones.is_empty());
    let old = r#"[{"number":0,"kind":"thin_gap","size":0.9,"cell":2.0,
        "location":[1.0,2.0,0.45],"area":400.0,"lines":[],
        "action":"stop","by_hand":false}]"#;
    let small: Vec<StoredSmall> = serde_json::from_str(old).expect("reads");
    assert_eq!(small[0].feature.action, Action::Stop);
    assert!(small[0].cap.is_none() && small[0].not_capped.is_none());
    assert!(small[0].feature.triangles.is_empty());
    let log: HealLog = serde_json::from_str(r#"{"entries":[]}"#).expect("reads");
    assert!(log.entries.is_empty() && log.source.is_none());
}
