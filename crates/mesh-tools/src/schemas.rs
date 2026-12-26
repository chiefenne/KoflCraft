//! JSON Schemas of the tool inputs and outputs (AG-6, AG-12), written by
//! hand from the engine's types. The inputs are the same for every front
//! end; configurations are given inline, files by path.

use mesh_engine::SCHEMA_VERSION;
use serde_json::{Value, json};

pub(crate) fn point() -> Value {
    json!({ "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3 })
}

/// Solid parts of a STEP file by name.
pub(crate) fn parts() -> Value {
    json!({"type": "array", "items": {"type": "string", "minLength": 1}})
}

pub(crate) fn path() -> Value {
    json!({ "type": "string", "minLength": 1, "description": "A file path, relative to the working directory (or the first write root of `kofl mcp`)" })
}

/// The resolution of a STEP file (FS-05).
pub(crate) fn resolution() -> Value {
    json!({
        "type": "object",
        "additionalProperties": false,
        "description": "How finely the faces of a STEP file are cut into triangles: a preset and own values instead of its; without it the normal resolution",
        "properties": {
            "preset": { "enum": ["coarse", "normal", "fine"] },
            "chord": { "type": "number", "exclusiveMinimum": 0, "description": "Largest distance of a triangle from the exact face (m)" },
            "angle_deg": { "type": "number", "minimum": 1, "maximum": 15, "description": "Largest turn over one triangle (degrees)" },
            "max_edge": { "type": "number", "exclusiveMinimum": 0, "description": "Longest triangle edge (m)" }
        }
    })
}

pub(crate) fn mesh_config() -> Value {
    let point = point();
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": ["schema_version", "domain", "sites"],
        "properties": {
            "schema_version": { "const": SCHEMA_VERSION },
            "domain": {
                "type": "object",
                "additionalProperties": false,
                "required": ["min", "max"],
                "properties": { "min": point, "max": point }
            },
            "sites": { "type": "array", "items": point, "minItems": 1 },
            "fixture_id": { "type": ["string", "null"] },
            "seed": { "type": ["integer", "null"], "minimum": 0 }
        }
    })
}

/// The size sources and frames of `size` in mesh settings (GRD-02, GRD-03).
pub(crate) fn grading_listing() -> Value {
    let positive = json!({"type": "number", "exclusiveMinimum": 0});
    let nonnegative = json!({"type": "number", "minimum": 0});
    let p = point();
    let name = json!({"type": "string", "minLength": 1});
    let shape = |kind: &str, props: Value| {
        let mut props = props;
        props["type"] = json!({ "const": kind });
        object_schema(props)
    };
    let point_shape = shape("point", json!({"point": p}));
    let segment = shape("segment", json!({"start": p, "end": p}));
    let plane = shape("plane", json!({"point": p, "normal": p}));
    let cuboid = shape("box", json!({"min": p, "max": p}));
    let slab = shape(
        "slab",
        json!({"axis": {"enum": ["x", "y", "z"]}, "min": {"type": "number"}, "max": {"type": "number"}}),
    );
    let sphere = shape("sphere", json!({"centre": p, "radius": positive}));
    let cylinder = shape(
        "cylinder",
        json!({"start": p, "end": p, "radius": positive}),
    );
    let cone = shape(
        "cone",
        json!({"start": p, "end": p, "start_radius": nonnegative, "end_radius": nonnegative}),
    );
    let frame = json!({"type": "string", "description": "A frame name; `global` when absent"});
    let datum = input(
        json!({
            "kind": {"const": "datum"}, "name": name,
            "shape": {"oneOf": [point_shape, segment, plane, cuboid, slab, sphere, cylinder, cone]},
            "size": positive,
            "distance": {"type": "number", "minimum": 0, "description": "The size holds within this distance; default 0"},
            "growth": {"type": "number", "exclusiveMinimum": 1, "description": "Size growth per unit distance is growth - 1, capped at gradation - 1; default gradation"},
            "frame": frame
        }),
        &["distance", "growth", "frame"],
    );
    let region = input(
        json!({
            "kind": {"const": "region"}, "name": name,
            "shape": {"oneOf": [cuboid, slab, cylinder]},
            "size": positive, "frame": frame
        }),
        &["frame"],
    );
    let frame_def = object_schema(json!({"name": name, "origin": p, "x_axis": p, "y_axis": p}));
    object_schema(json!({
        "sources": {"type": "array", "items": {"oneOf": [datum, region]}},
        "frames": {"type": "array", "items": frame_def},
    }))
}

/// An object schema with every property required, unless `optional`.
pub(crate) fn input(properties: Value, optional: &[&str]) -> Value {
    let required: Vec<_> = properties
        .as_object()
        .map(|o| {
            o.keys()
                .filter(|k| !optional.contains(&k.as_str()))
                .cloned()
                .collect()
        })
        .unwrap_or_default();
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": required,
        "properties": properties
    })
}

/// The output schema of a mesh tool by its legacy name.
pub(crate) fn output_schema(name: &str) -> Value {
    let version = json!({ "const": SCHEMA_VERSION });
    let string = json!({ "type": "string" });
    let count = json!({ "type": "integer", "minimum": 0 });
    let number = json!({ "type": "number" });
    let fixture = json!({ "type": ["string", "null"] });
    let seed = json!({ "type": ["integer", "null"], "minimum": 0 });
    let digest = json!({ "type": "string", "pattern": "^[a-f0-9]{64}$" });
    let point = json!({ "type": "array", "items": number, "minItems": 3, "maxItems": 3 });
    let build = object_schema(json!({
        "algorithm": string, "engine_version": string, "operating_system": string,
        "architecture": string, "debug_assertions": { "type": "boolean" }, "elapsed_micros": count,
        "input_digest": digest, "config_digest": digest, "topology_digest": digest, "mesh_digest": digest
    }));
    let check = object_schema(json!({
        "schema_version": version, "valid": { "const": true }, "vertices": count,
        "faces": count, "internal_faces": count, "boundary_faces": count, "cells": count,
        "total_volume": number, "domain_volume": number, "relative_volume_error": number,
        "conservation_tolerance": number, "geometry_tolerance": number, "topology_digest": digest
    }));
    match name {
        "inspect_domain" => object_schema(json!({
            "schema_version": version, "domain": object_schema(json!({ "min": point, "max": point })),
            "site_count": count, "fixture_id": fixture, "seed": seed, "algorithm": string,
            "limitations": { "type": "array", "items": string }
        })),
        "generate_mesh" => {
            object_schema(json!({ "schema_version": version, "artifact": string, "build": build }))
        }
        "check_mesh" => check,
        "mesh_report" => {
            let cell = object_schema(json!({
                "centroid": point, "volume": number, "face_count": count, "neighbour_count": count
            }));
            let face = object_schema(json!({
                "centroid": point, "normal": point, "area": number,
                "non_orthogonality_degrees": number, "skewness": number
            }));
            let full = object_schema(json!({
                "schema_version": version, "fixture_id": fixture, "seed": seed,
                "build": build, "validation": check,
                "cells": { "type": "array", "items": cell },
                "faces": { "type": "array", "items": face }
            }));
            let maybe = json!({ "type": ["number", "null"] });
            let paged = object_schema(json!({
                "schema_version": version, "fixture_id": fixture, "seed": seed,
                "build": build, "validation": check,
                "summary": object_schema(json!({
                    "cells": count, "faces": count,
                    "min_cell_volume": maybe, "max_cell_volume": maybe,
                    "max_non_orthogonality_degrees": maybe, "max_skewness": maybe
                })),
                "page": object_schema(json!({
                    "rows": { "enum": ["cells", "faces"] }, "offset": count, "count": count,
                    "items": { "type": "array", "items": { "anyOf": [cell, face] } },
                    "next_cursor": { "type": ["string", "null"] }
                }))
            }));
            json!({ "anyOf": [full, paged] })
        }
        "export_mesh" => object_schema(json!({
            "schema_version": version, "output": string, "format": string,
            "files": { "type": "array", "items": object_schema(json!({ "path": string, "blake3": digest })) }
        })),
        _ => json!({ "type": "object" }),
    }
}

/// A patch role (BC-04, FC-04).
pub(crate) fn role() -> Value {
    json!({ "enum": ["wall", "inlet", "outlet", "symmetry", "interface", "periodic", "unspecified"] })
}

/// The motion of a periodic pair (BC-04): a translation, or a rotation
/// about an axis through a point by a right-handed angle.
pub(crate) fn motion() -> Value {
    let v3 = json!({"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3});
    json!({ "oneOf": [
        object_schema(json!({ "translation": v3 })),
        object_schema(json!({ "rotation": object_schema(json!({
            "point": v3, "axis": v3, "angle_deg": {"type": "number"}
        })) })),
    ]})
}

fn name() -> Value {
    json!({ "type": "string", "pattern": "^[A-Za-z0-9_-]{1,64}$" })
}

fn names() -> Value {
    json!({ "type": "array", "items": name() })
}

fn angle() -> Value {
    json!({ "type": "number", "minimum": 0, "maximum": 180, "description": "Degrees" })
}

/// The fields of every selection tool, with `extra` and its optional keys.
fn selection(extra: Value, optional: &[&str]) -> Value {
    let mut properties = json!({
        "surface": path(), "patches": path(), "output": path(),
        "name": name(), "role": role(), "within": names()
    });
    let mut keep = vec!["patches", "role", "within"];
    keep.extend_from_slice(optional);
    if let (Some(p), Some(e)) = (properties.as_object_mut(), extra.as_object()) {
        p.extend(e.clone());
    }
    input(properties, &keep)
}

pub(crate) fn patch_plane() -> Value {
    selection(
        json!({"point": point(), "normal": point(),
               "tolerance": {"type": "number", "minimum": 0, "description": "Largest distance of a corner from the plane; default 1e-6 of the longest extent"}}),
        &["tolerance"],
    )
}

pub(crate) fn patch_box() -> Value {
    selection(
        json!({"min": point(), "max": point(), "contain": {"enum": ["centroid", "all_corners"]}}),
        &["contain"],
    )
}

pub(crate) fn patch_normal() -> Value {
    selection(json!({"direction": point(), "max_angle_deg": angle()}), &[])
}

pub(crate) fn patch_grow() -> Value {
    selection(
        json!({"seed_facet": {"type": "integer", "minimum": 0}, "seed_point": point(),
               "feature_angle_deg": angle()}),
        &["seed_facet", "seed_point"],
    )
}

pub(crate) fn patch_split() -> Value {
    input(
        json!({"surface": path(), "patches": path(), "output": path(), "patch": name(),
               "feature_angle_deg": angle(), "names": names()}),
        &["patches", "feature_angle_deg", "names"],
    )
}

pub(crate) fn patch_merge() -> Value {
    input(
        json!({"surface": path(), "patches": path(), "output": path(),
               "merge": {"type": "array", "items": name(), "minItems": 1}, "name": name(), "role": role()}),
        &["patches", "role"],
    )
}

/// The result of a `patch.*` tool that writes a map.
pub(crate) fn patch_result() -> Value {
    let string = json!({ "type": "string" });
    let digest = json!({ "type": "string", "pattern": "^[a-f0-9]{64}$" });
    object_schema(json!({
        "format": {"const": "koflcraft.patch-result"}, "format_version": string,
        "output": string,
        "files": { "type": "array", "items": object_schema(json!({ "path": string, "blake3": digest })) },
        "change": input(json!({
            "facets_changed": {"type": "integer", "minimum": 0}, "created": names(), "removed": names(),
            "unpaired": names(), "zones": names(), "removed_zones": names()
        }), &["unpaired", "zones", "removed_zones"]),
        "summary": patch_summary()
    }))
}

/// `patch.detect_ports`: a patch result plus the ranked candidates.
pub(crate) fn patch_detect_ports() -> Value {
    let mut schema = patch_result();
    let number = json!({ "type": "number" });
    let count = json!({ "type": "integer", "minimum": 0 });
    let candidate = object_schema(json!({
        "id": count, "facets": count,
        "facet_span": {"type": "array", "items": count, "minItems": 2, "maxItems": 2},
        "area": number, "centre": point(), "normal": point(), "equivalent_radius": number,
        "circularity": number, "rim_edges": count, "pipe_end_rim": number,
        "rim_angle_deg": {"type": "array", "items": number, "minItems": 2, "maxItems": 2},
        "score": number
    }));
    schema["properties"]["detection"] = object_schema(json!({
        "inlet": count, "outlet": count, "port_facets": count, "planar_regions": count,
        "disc_regions": count, "margin": number,
        "candidates": {"type": "array", "items": candidate}, "note": {"type": "string"}
    }));
    schema["required"]
        .as_array_mut()
        .unwrap()
        .push(json!("detection"));
    schema
}

/// `grading.add` and `grading.remove`: the new settings file and its sources.
pub(crate) fn grading_result() -> Value {
    let string = json!({ "type": "string" });
    object_schema(json!({
        "format": {"const": "koflcraft.grading-result"}, "format_version": string,
        "output": string,
        "files": { "type": "array", "items": object_schema(json!({ "path": string, "blake3": {"type": "string", "pattern": "^[a-f0-9]{64}$"} })) },
        "grading": grading_listing()
    }))
}

/// A zero-thickness shell in mesh settings (SHL-01).
pub(crate) fn shell_config() -> Value {
    let point = json!({"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3});
    let mut schema = input(
        json!({
            "name": {"type": "string", "minLength": 1, "description": "The shell's name; its sides become the wall patches `<name>` (the side its normal points into) and `<name>_back`"},
            "polygon": {"type": "array", "items": point, "minItems": 3, "description": "A planar convex polygon, corners counter-clockwise about the `name` side; it may reach past the wall (the part outside the fluid is ignored)"},
            "size": {"type": "number", "exclusiveMinimum": 0, "description": "Cell size on the shell; default: the build's max_size or an eighth of the shell's narrow width, whichever is smaller"},
            "edge_size": {"type": "number", "exclusiveMinimum": 0, "description": "Cell size along the free edges; default: half the shell's size"},
        }),
        &["size", "edge_size"],
    );
    schema["description"] = json!("A zero-thickness shell (baffle, plate, fin)");
    schema
}

/// `shell.list`: the shells of mesh settings with their sizes.
pub(crate) fn shell_listing() -> Value {
    let size = json!({"type": ["number", "null"]});
    let string = json!({"type": "string"});
    let point = json!({"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3});
    object_schema(json!({
        "shells": {"type": "array", "items": object_schema(json!({
            "name": string,
            "sides": object_schema(json!({"front": string, "back": string})),
            "polygon": {"type": "array", "items": point},
            "normal": point,
            "polygon_area": {"type": "number"},
            "size": size, "size_from": string,
            "edge_size": size, "edge_size_from": string,
        }))}
    }))
}

/// `shell.add` and `shell.remove`: the new settings file and its shells.
pub(crate) fn shell_result() -> Value {
    let string = json!({ "type": "string" });
    object_schema(json!({
        "format": {"const": "koflcraft.shell-result"}, "format_version": string,
        "output": string,
        "files": { "type": "array", "items": object_schema(json!({ "path": string, "blake3": {"type": "string", "pattern": "^[a-f0-9]{64}$"} })) },
        "shells": shell_listing()["properties"]["shells"]
    }))
}

/// `patch.propose`: a patch result plus the classified regions.
pub(crate) fn patch_propose() -> Value {
    let mut schema = patch_result();
    let number = json!({ "type": "number" });
    let count = json!({ "type": "integer", "minimum": 0 });
    let mut region = object_schema(json!({
        "id": count, "patch": name(), "kind": {"enum": ["plane", "cylinder", "sphere", "freeform"]},
        "suggestion": {"enum": ["opening", "box_side", "sector_cut", "wall"]},
        "facets": count, "area": number, "centre": point(), "normal": point(), "axis": point(),
        "axis_point": point(), "radius": number, "length": number, "fit_error": number,
        "box_side": {"enum": ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]},
        "opening_score": number,
        "bounds": {"type": "array", "items": point(), "minItems": 2, "maxItems": 2},
        "neighbours": {"type": "array", "items": count}
    }));
    region["required"] = json!([
        "id",
        "patch",
        "kind",
        "suggestion",
        "facets",
        "area",
        "centre",
        "fit_error",
        "bounds",
        "neighbours"
    ]);
    schema["properties"]["proposal"] = object_schema(json!({
        "feature_angle_deg": number,
        "regions": {"type": "array", "items": region},
        "needs_role": names(), "next": {"type": "string"}
    }));
    // only when the part is a sector between two cut faces, or a half
    // model (180 degrees, two to the whole part, one cut face); `paired`
    // for a passage of a vaned wheel, whose cut faces are a periodic pair
    schema["properties"]["proposal"]["properties"]["sector"] = object_schema(json!({
        "axis_point": point(), "axis": point(),
        "angle_deg": {"type": "number", "exclusiveMinimum": 0, "maximum": 180},
        "count": {"type": "integer", "minimum": 2},
        "patches": {"type": "array", "items": name(), "minItems": 1, "maxItems": 2},
        "revolved": {"type": "number", "minimum": 0, "maximum": 1},
        "paired": {"type": "boolean"}
    }));
    schema["required"]
        .as_array_mut()
        .unwrap()
        .push(json!("proposal"));
    schema
}

/// `bc.skeleton`: the written case skeleton and what it leaves open.
pub(crate) fn bc_skeleton() -> Value {
    let string = json!({ "type": "string" });
    let patch = object_schema(json!({
        "name": name(), "role": role(), "foehncraft_type": {"type": ["string", "null"]},
        "todo": {"type": "array", "items": string}
    }));
    let region = object_schema(json!({
        "name": name(), "kind": {"enum": ["fluid", "solid", "porous"]}, "material": {"type": ["string", "null"]},
        "todo": {"type": "array", "items": string}
    }));
    object_schema(json!({
        "format": {"const": "koflcraft.bc-skeleton"}, "format_version": string,
        "case_format": string, "mesh": string, "output": string,
        "regions": {"type": "array", "items": region},
        "files": { "type": "array", "items": object_schema(json!({ "path": string, "blake3": {"type": "string", "pattern": "^[a-f0-9]{64}$"} })) },
        "patches": {"type": "array", "items": patch},
        "needs_role": names()
    }))
}

/// `koflcraft.patch-summary`: evidence per patch and the BC-06 check.
pub(crate) fn patch_summary() -> Value {
    let count = json!({ "type": "integer", "minimum": 0 });
    let number = json!({ "type": "number" });
    let point = point();
    let patch = input(
        json!({
            "name": name(), "role": role(), "foehncraft_type": {"type": ["string", "null"]},
            "source_name": {"type": "string"}, "facets": count, "area": number,
            "normal": {"anyOf": [point, {"type": "null"}]}, "max_normal_deviation_deg": number,
            "bounds": {"anyOf": [{"type": "array", "items": point, "minItems": 2, "maxItems": 2}, {"type": "null"}]},
            "regions": count, "neighbours": names(),
            "periodic": object_schema(json!({ "partner": name(), "motion": motion() }))
        }),
        &["source_name", "periodic"],
    );
    object_schema(json!({
        "format": {"const": "koflcraft.patch-summary"}, "format_version": {"type": "string"},
        "source_sha256": {"type": "string", "pattern": "^[a-f0-9]{64}$"},
        "facet_count": count, "area": number, "every_facet_in_one_patch": {"const": true},
        "patches": {"type": "array", "items": patch}
    }))
}

/// A result described by its tool's documentation: an object.
pub(crate) fn open_object() -> Value {
    json!({ "type": "object" })
}

pub(crate) fn object_schema(properties: Value) -> Value {
    let required: Vec<_> = properties
        .as_object()
        .map(|o| o.keys().cloned().collect())
        .unwrap_or_default();
    json!({
        "type": "object",
        "additionalProperties": false,
        "required": required,
        "properties": properties
    })
}

/// The input of `block.template` (BS-03).
pub(crate) fn block_template() -> Value {
    let positive = json!({"type": "number", "exclusiveMinimum": 0});
    let count = json!({"type": "integer", "minimum": 1});
    let channel = input(
        json!({"template": {"const": "channel"}, "length": positive, "width": positive,
               "height": positive, "cells": {"type": "array", "items": count, "minItems": 3, "maxItems": 3},
               "wall_spacing": positive}),
        &["wall_spacing"],
    );
    let pipe = input(
        json!({"template": {"const": "pipe_ogrid"}, "radius": positive, "length": positive,
               "core_fraction": {"type": "number", "exclusiveMinimum": 0.1, "exclusiveMaximum": 0.9},
               "core_cells": count, "radial_cells": count, "axial_cells": count,
               "wall_spacing": positive}),
        &["core_fraction", "wall_spacing"],
    );
    let elbow = input(
        json!({"template": {"const": "elbow"}, "radius": positive, "bend_radius": positive,
               "angle": {"type": "number", "exclusiveMinimum": 0, "maximum": 180},
               "inlet_length": {"type": "number", "minimum": 0},
               "outlet_length": {"type": "number", "minimum": 0},
               "core_fraction": {"type": "number", "exclusiveMinimum": 0.1, "exclusiveMaximum": 0.9},
               "core_cells": count, "radial_cells": count, "axial_cells": count,
               "wall_spacing": positive}),
        &[
            "inlet_length",
            "outlet_length",
            "core_fraction",
            "wall_spacing",
        ],
    );
    let airfoil = input(
        json!({"template": {"const": "airfoil_cgrid"},
               "naca": {"type": "string", "pattern": "^[0-9]{4}$"},
               "coordinates": {"type": "string"},
               "chord": positive, "span": positive, "farfield": positive, "wake_length": positive,
               "surface_cells": {"type": "integer", "minimum": 2}, "normal_cells": count,
               "wake_cells": count, "span_cells": count, "wall_spacing": positive,
               "leading_edge_spacing": positive, "trailing_edge_spacing": positive}),
        &[
            "naca",
            "coordinates",
            "chord",
            "span_cells",
            "leading_edge_spacing",
            "trailing_edge_spacing",
        ],
    );
    let naca = json!({"type": "string", "pattern": "^[0-9]{4}$"});
    let main_section = input(
        json!({"naca": naca, "coordinates": {"type": "string"}}),
        &["naca", "coordinates"],
    );
    let element = input(
        json!({"naca": naca, "coordinates": {"type": "string"},
               "chord": positive,
               "deflection": {"type": "number", "minimum": -80, "maximum": 80,
                              "description": "Degrees: slat nose down, flap trailing edge down"},
               "gap": positive,
               "overlap": {"type": "number", "exclusiveMaximum": 0,
                           "description": "Over the main chord; negative: the elements follow each other along x"}}),
        &["naca", "coordinates"],
    );
    let multi = input(
        json!({"template": {"const": "multi_element_airfoil"},
               "main": main_section, "slat": element, "flap": element,
               "chord": positive, "span": positive, "farfield": positive, "wake_length": positive,
               "surface_cells": {"type": "integer", "minimum": 8}, "normal_cells": count,
               "wake_cells": count, "span_cells": count, "thickness_cells": count,
               "gap_cells": count, "upstream_cells": count, "wall_spacing": positive,
               "trailing_edge_thickness": {"type": "number", "exclusiveMinimum": 0, "maximum": 0.05}}),
        &[
            "slat",
            "flap",
            "chord",
            "span_cells",
            "thickness_cells",
            "gap_cells",
            "upstream_cells",
            "trailing_edge_thickness",
        ],
    );
    let angle = json!({"type": "number", "minimum": -360, "maximum": 360,
                       "description": "Degrees from +x (downstream) towards +y"});
    let equal_fins = input(
        json!({"count": {"type": "integer", "minimum": 1, "maximum": 200}, "thickness": positive,
               "length": positive, "first_angle": angle}),
        &["first_angle"],
    );
    let fin = input(
        json!({"angle": angle, "thickness": positive, "length": positive}),
        &[],
    );
    let material = json!({"type": "string", "minLength": 1});
    let finned = input(
        json!({"template": {"const": "finned_pipe"},
               "outer_diameter": positive, "wall_thickness": positive, "length": positive,
               "fins": {"description": "`count` equal fins evenly round the pipe, or a list with an angle, a thickness and a length for each",
                        "oneOf": [equal_fins, {"type": "array", "items": fin, "minItems": 1, "maxItems": 200}]},
               "air_box": input(json!({"upstream": positive, "downstream": positive, "side": positive}), &[]),
               "refine": {"type": "number", "minimum": 0.2, "maximum": 8, "default": 1,
                          "description": "2 halves every cell of the section"},
               "air_spacing": positive, "water_spacing": positive,
               "growth": {"type": "number", "exclusiveMinimum": 1, "maximum": 2},
               "wall_cells": count, "fin_cells": count, "length_cells": count,
               "materials": input(json!({"water": material, "metal": material, "air": material}),
                                  &["water", "metal", "air"]),
               "separate_fins": {"type": "boolean", "default": false,
                                 "description": "The zones `pipe`, `fin_1`, … in place of the one zone `metal`"}}),
        &[
            "refine",
            "air_spacing",
            "water_spacing",
            "growth",
            "wall_cells",
            "fin_cells",
            "length_cells",
            "materials",
            "separate_fins",
        ],
    );
    let corner_counts = |n: usize| {
        json!({"type": "array", "items": count, "minItems": n, "maxItems": n,
               "description": "Cells per corner: the side from corner i to corner j gets cells[i] + cells[j]"})
    };
    let xy = json!({"type": "array", "items": {"type": "number"}, "minItems": 2, "maxItems": 2});
    let triangle = input(
        json!({"template": {"const": "triangle"},
               "corners": {"type": "array", "items": xy, "minItems": 3, "maxItems": 3},
               "cells": corner_counts(3), "span": positive, "span_cells": count}),
        &["corners", "span_cells"],
    );
    let tetrahedron = input(
        json!({"template": {"const": "tetrahedron"},
               "corners": {"type": "array", "items": point(), "minItems": 4, "maxItems": 4},
               "cells": corner_counts(4)}),
        &["corners"],
    );
    json!({"oneOf": [channel, pipe, elbow, airfoil, multi, finned, triangle, tetrahedron]})
}

/// A block edge by its two vertex indices.
fn block_edge() -> Value {
    json!({"type": "array", "items": {"type": "integer", "minimum": 0}, "minItems": 2, "maxItems": 2,
           "description": "The edge's two vertex indices; laws and spline points run from the first to the second"})
}

/// An edge law of the topology file (BS-06).
pub(crate) fn block_distribution() -> Value {
    let positive = json!({"type": "number", "exclusiveMinimum": 0});
    json!({"oneOf": [
        input(json!({"law": {"const": "uniform"}}), &[]),
        input(json!({"law": {"const": "geometric"}, "first": positive, "last": positive}), &["first", "last"]),
        input(json!({"law": {"const": "tanh"}, "first": positive, "last": positive}), &[]),
        input(
            json!({"law": {"const": "growth"}, "first": positive, "first_ratio": {"type": "number", "minimum": 1},
                   "last": positive, "last_ratio": {"type": "number", "minimum": 1}, "largest": positive}),
            &["first", "first_ratio", "last", "last_ratio", "largest"],
        ),
        input(
            json!({"law": {"const": "tabulated"},
                   "fractions": {"type": "array", "items": {"type": "number", "minimum": 0, "maximum": 1}, "minItems": 2,
                                 "description": "Node positions as fractions of the edge length, 0 first and 1 last, increasing; one more than the edge's cells"}}),
            &[],
        ),
    ]})
}

/// An edge curve of the topology file.
pub(crate) fn block_curve() -> Value {
    json!({"oneOf": [
        input(json!({"kind": {"const": "line"}}), &[]),
        input(json!({"kind": {"const": "arc"}, "through": point()}), &[]),
        input(json!({"kind": {"const": "spline"}, "through": {"type": "array", "items": point(), "minItems": 1}}), &[]),
    ]})
}

pub(crate) fn block_set_count() -> Value {
    input(
        json!({"topology": path(), "output": path(), "edge": block_edge(),
               "cells": {"type": "integer", "minimum": 1}}),
        &[],
    )
}

pub(crate) fn block_set_distribution() -> Value {
    input(
        json!({"topology": path(), "output": path(), "edge": block_edge(),
               "distribution": block_distribution()}),
        &[],
    )
}

pub(crate) fn block_set_edge_curve() -> Value {
    input(
        json!({"topology": path(), "output": path(), "edge": block_edge(), "curve": block_curve()}),
        &[],
    )
}

/// The surface a tie or a way names.
fn recipe_surface() -> Value {
    json!({"type": "string", "minLength": 1, "description": "An STL or STEP surface of the topology"})
}

/// A line of a surface, numbered as `block.check` lists them.
fn recipe_line() -> Value {
    json!({"type": "integer", "minimum": 0,
           "description": "STL crease number or STEP edge number, as block.check lists them under surface_edges"})
}

/// What a corner is tied to (format 1.3).
pub(crate) fn block_tie() -> Value {
    json!({"oneOf": [
        input(json!({"on": {"const": "fixed"}, "surface": recipe_surface(),
                     "at": {"type": "string", "enum": ["line_corner", "triangle_corner"],
                            "description": "line_corner: where kept lines end or meet; triangle_corner: a corner of the STL's triangles"}}), &[]),
        input(json!({"on": {"const": "line"}, "surface": recipe_surface(), "line": recipe_line()}), &[]),
        input(json!({"on": {"const": "wall"}, "surface": recipe_surface()}), &[]),
    ]})
}

/// How an edge finds its way (format 1.3).
pub(crate) fn block_way() -> Value {
    let pair = json!({"type": "array", "items": index(), "minItems": 2, "maxItems": 2});
    json!({"oneOf": [
        input(json!({"kind": {"const": "rule"}}), &[]),
        input(json!({"kind": {"const": "line"}, "surface": recipe_surface(), "line": recipe_line(),
                     "forward": {"type": "boolean", "description": "false: the other way round a closed line (default true)"}}),
              &["forward"]),
        input(json!({"kind": {"const": "shortest"}, "surface": recipe_surface()}), &[]),
        input(json!({"kind": {"const": "plane_cut"}, "surface": recipe_surface(), "normal": point()}), &[]),
        input(json!({"kind": {"const": "nearest"}, "surface": recipe_surface()}), &[]),
        input(json!({"kind": {"const": "straight"}}), &[]),
        input(json!({"kind": {"const": "mean_bend"},
                     "of": {"type": "array", "items": pair, "minItems": 4, "maxItems": 4,
                            "description": "The four edges whose mean bend the edge follows (an O-grid's inner edge)"}}), &[]),
    ]})
}

pub(crate) fn block_set_tie() -> Value {
    input(
        json!({"topology": path(), "output": path(), "vertex": index(), "tie": block_tie()}),
        &["tie"],
    )
}

pub(crate) fn block_set_edge_way() -> Value {
    input(
        json!({"topology": path(), "output": path(), "edge": block_edge(), "way": block_way(),
               "must_pass": {"type": "array", "items": point(),
                             "description": "Points the way passes through, in order from the edge's first vertex"}}),
        &["way", "must_pass"],
    )
}

pub(crate) fn block_set_block_name() -> Value {
    input(
        json!({"topology": path(), "output": path(), "block": index(),
               "name": {"type": "string", "minLength": 1}}),
        &["name"],
    )
}

pub(crate) fn block_move_vertex() -> Value {
    input(
        json!({"topology": path(), "output": path(), "vertex": {"type": "integer", "minimum": 0},
               "to": point(), "by": point()}),
        &["to", "by"],
    )
}

pub(crate) fn block_set_patch() -> Value {
    input(
        json!({"topology": path(), "output": path(), "name": {"type": "string"},
               "rename": name(), "role": role()}),
        &["rename", "role"],
    )
}

pub(crate) fn block_set_zone() -> Value {
    input(
        json!({"topology": path(), "output": path(), "name": name(),
               "kind": {"enum": ["fluid", "solid", "porous"]},
               "material": {"type": "string", "minLength": 1},
               "blocks": {"type": "array", "items": index(), "minItems": 1}}),
        &["kind", "material", "blocks"],
    )
}

pub(crate) fn block_set_faces() -> Value {
    input(
        json!({"topology": path(), "output": path(),
               "faces": {"type": "array", "minItems": 1,
                         "items": {"type": "array", "items": index(), "minItems": 4, "maxItems": 4},
                         "description": "Boundary faces of blocks by their four corners, in any order and winding"},
               "patch": name(), "role": role(),
               "surface": {"type": "string", "description": "The surface the faces lie on (the grid is put onto it); absent: none"}}),
        &["role", "surface"],
    )
}

pub(crate) fn block_surface_shape() -> Value {
    let axis = point();
    let near = json!({"type": "string", "minLength": 1,
                      "description": "A file path relative to the topology file's folder"});
    json!({"oneOf": [
        input(json!({"kind": {"const": "stl"}, "file": near.clone(), "patch_map": near,
                     "patches": {"type": "array", "items": {"type": "string"}}}),
              &["patch_map", "patches"]),
        input(json!({"kind": {"const": "step"}, "file": near.clone(),
                     "bodies": {"type": "array", "items": {"type": "string"}},
                     "faces": {"type": "array", "items": index()}}),
              &["bodies", "faces"]),
        input(json!({"kind": {"const": "cylinder"}, "point": point(), "axis": axis,
                     "radius": {"type": "number", "exclusiveMinimum": 0}}), &[]),
        input(json!({"kind": {"const": "torus"}, "centre": point(), "axis": point(),
                     "major": {"type": "number", "exclusiveMinimum": 0},
                     "minor": {"type": "number", "exclusiveMinimum": 0}}), &[]),
    ]})
}

pub(crate) fn block_set_surface() -> Value {
    let face = json!({"type": "array", "items": index(), "minItems": 4, "maxItems": 4});
    input(
        json!({"topology": path(), "output": path(), "name": {"type": "string"},
               "shape": block_surface_shape(), "patch": {"type": "string"},
               "faces": {"type": "array", "items": face, "minItems": 1}}),
        &["shape", "patch", "faces"],
    )
}

pub(crate) fn block_set_edges() -> Value {
    let ids = json!({"type": "array", "items": index(), "minItems": 1});
    input(
        json!({"topology": path(), "output": path(),
               "surface": {"type": "string", "description": "The STL or STEP surface's name"},
               "class": {"type": "string", "enum": ["keep", "relax", "auto"],
                         "description": "keep: exact, block edges follow it; relax: the grid crosses it; auto: the proposal again"},
               "edges": {"type": "array", "items": index(), "minItems": 1,
                         "description": "STEP edge numbers or STL crease numbers, as block.check lists them under surface_edges"},
               "faces": {"description": "STEP face numbers: every edge between two of them (a face group)", "allOf": [ids]}}),
        &["edges", "faces"],
    )
}

pub(crate) fn block_edit_result() -> Value {
    json!({"type": "object", "description": "`koflcraft.block-result` with the written file, its check and the `change` (blocks, edges, vertices, patches, reference_removed)"})
}

fn index() -> Value {
    json!({"type": "integer", "minimum": 0})
}

pub(crate) fn block_add_vertex() -> Value {
    input(
        json!({"topology": path(), "output": path(), "point": point()}),
        &[],
    )
}

pub(crate) fn block_remove_vertex() -> Value {
    input(
        json!({"topology": path(), "output": path(), "vertex": index()}),
        &[],
    )
}

pub(crate) fn block_weld_vertices() -> Value {
    input(
        json!({"topology": path(), "output": path(),
               "pairs": {"type": "array", "minItems": 1,
                         "items": {"type": "array", "items": index(), "minItems": 2, "maxItems": 2},
                         "description": "Pairs [welded, kept]: the first vertex of each pair is put onto the second"}}),
        &[],
    )
}

pub(crate) fn block_add_block() -> Value {
    let count = json!({"type": "integer", "minimum": 1});
    input(
        json!({"topology": path(), "output": path(),
               "vertices": {"type": "array", "items": index(), "minItems": 8, "maxItems": 8,
                            "description": "Corners in the local frame: (0,0,0) (1,0,0) (1,1,0) (0,1,0), then the same at k = 1; right-handed"},
               "cells": {"type": "array", "items": count, "minItems": 3, "maxItems": 3},
               "domain": {"type": "string"}, "patch": name(), "role": role()}),
        &["domain", "patch", "role"],
    )
}

pub(crate) fn block_remove_block() -> Value {
    input(
        json!({"topology": path(), "output": path(), "block": index(), "patch": name(), "role": role()}),
        &["patch", "role"],
    )
}

pub(crate) fn block_split_triangle() -> Value {
    input(
        json!({"topology": path(), "output": path(), "block": index(),
               "vertex": {"type": "integer", "minimum": 0, "description": "The block's flat corner (at least 120°)"},
               "along": {"type": "integer", "minimum": 0, "description": "3D: the other end of the flat block edge at `vertex`; the flattest edge there when absent"},
               "cells": {"type": "integer", "minimum": 1, "description": "Cells of the new row; from the triangle's spacing when absent"},
               "stop": {"type": "string", "enum": ["sheet", "t_junction"], "description": "Where the new row ends: `sheet` (default) cuts every block on its way to the boundary in two; `t_junction` keeps the neighbouring blocks whole with a T-junction on their edges and fits the counts (one integer per sheet)"}}),
        &["along", "cells", "stop"],
    )
}

pub(crate) fn block_split_tet() -> Value {
    input(
        json!({"topology": path(), "output": path(), "block": index(),
               "corner": {"type": "integer", "minimum": 0, "description": "The tet's corner P0, where three of the block's faces are triangles with one flat corner each; the best one when absent"},
               "cells": {"type": "integer", "minimum": 1, "description": "The new count n0, added to the three edges at `corner`; when absent the mean of the block's counts (conformal) or the coarsest from half its largest count up whose tet cells reach a scaled Jacobian of 0.4 (non-conformal)"},
               "stop": {"type": "string", "enum": ["sheet", "t_junction"], "description": "Where the new row ends beyond the tet and its neighbour columns: `sheet` (default) cuts every block on its way to the boundary in two; `t_junction` keeps those blocks whole with a T-junction on their edges and fits the counts"},
               "join": {"type": "string", "enum": ["auto", "conformal_only", "non_conformal"], "description": "How the tet meets the blocks on its triangles: `auto` (default) conformal where they can take a prism column, else a non-conformal interface joined into polyhedra; `conformal_only` refuses instead; `non_conformal` always leaves them as they are"}}),
        &["corner", "cells", "stop", "join"],
    )
}

pub(crate) fn block_optimize_layout() -> Value {
    input(
        json!({"topology": path(), "output": path(),
               "triangle_splits": {"type": "boolean", "description": "Split blocks with a corner of 150° or more into three where that measurably helps (default true)"}}),
        &["triangle_splits"],
    )
}

pub(crate) fn block_split_block() -> Value {
    input(
        json!({"topology": path(), "output": path(), "block": index(),
               "axis": {"type": "integer", "minimum": 0, "maximum": 2},
               "at": {"type": "integer", "minimum": 1, "description": "Split after this many cells along the axis"}}),
        &[],
    )
}

/// The input `config` of `motion.build` (MOT-09, MOT-10).
pub(crate) fn motion_config() -> Value {
    let positive = json!({"type": "number", "exclusiveMinimum": 0});
    let number = json!({"type": "number"});
    let count = json!({"type": "integer", "minimum": 1});
    let fraction = json!({"type": "number", "exclusiveMinimum": 0.1, "exclusiveMaximum": 0.9});
    let numbers = json!({"type": "array", "items": number});
    let layers = input(
        json!({"spacing": positive, "growth": {"type": "number", "exclusiveMinimum": 1},
               "min": count}),
        &["growth", "min"],
    );
    let limits = input(
        json!({"min_volume_ratio": {"type": "number", "exclusiveMinimum": 0, "maximum": 1},
               "max_non_orthogonality_deg": {"type": "number", "exclusiveMinimum": 0, "exclusiveMaximum": 90},
               "max_aspect_ratio": {"type": "number", "minimum": 1},
               "max_boundary_deviation": {"type": "number", "minimum": 0},
               "closure": positive}),
        &[
            "min_volume_ratio",
            "max_non_orthogonality_deg",
            "max_aspect_ratio",
            "max_boundary_deviation",
            "closure",
        ],
    );
    let transfer = json!({"enum": ["layers", "polyhedral"]});
    let radial_four = json!({"type": "array", "items": count, "minItems": 4, "maxItems": 4});
    let alternate = |radial: &Value| {
        input(
            json!({"radial_cells": radial, "core_fraction": fraction}),
            &["radial_cells", "core_fraction"],
        )
    };
    let law = json!({"oneOf": [
        input(json!({"kind": {"const": "crank_slider"}, "stroke": positive, "rod": positive,
                     "pin_offset": number, "crank_offset": number, "tdc": number}),
              &["pin_offset", "crank_offset", "tdc"]),
        input(json!({"kind": {"const": "harmonic"}, "amplitude": number, "phase": number}),
              &["phase"]),
        input(json!({"kind": {"const": "table"}, "theta": numbers, "s": numbers,
                     "interpolation": {"enum": ["linear", "cubic_periodic", "monotone_cubic"]}}),
              &[]),
    ]});
    let cylinder = input(
        json!({"case": {"const": "cylinder_piston"}, "bore": positive, "stroke": positive,
               "rod": positive, "pin_offset": number, "crank_offset": number,
               "compression_ratio": {"type": "number", "exclusiveMinimum": 1},
               "core_cells": count, "radial_cells": count, "core_fraction": fraction,
               "axial_cells": count, "layers": layers, "transfer": transfer,
               "alternate": alternate(&count), "motion": law, "period": positive,
               "overlap": {"type": "number", "minimum": 0}, "certificate_step": positive,
               "event_step": positive, "limits": limits}),
        &[
            "bore",
            "stroke",
            "rod",
            "pin_offset",
            "crank_offset",
            "compression_ratio",
            "core_cells",
            "radial_cells",
            "core_fraction",
            "axial_cells",
            "layers",
            "transfer",
            "alternate",
            "motion",
            "period",
            "overlap",
            "certificate_step",
            "event_step",
            "limits",
        ],
    );
    let angle = json!({"type": "number", "minimum": 0});
    let closed = input(json!({"from": angle, "to": angle}), &[]);
    let valve = input(
        json!({"case": {"const": "valve_in_pipe"}, "stem_radius": positive,
               "port_radius": positive, "valve_radius": positive, "pipe_radius": positive,
               "port_length": positive, "head_thickness": positive, "pipe_length": positive,
               "lift_min": positive, "lift_max": positive, "core_cells": count,
               "radial_cells": radial_four,
               "core_fraction": fraction, "port_cells": count, "gap_cells": count,
               "side_cells": count, "below_cells": count, "layers": layers,
               "transfer": transfer, "alternate": alternate(&radial_four),
               "closed": closed, "motion": law,
               "period": positive, "overlap": {"type": "number", "minimum": 0},
               "certificate_step": positive, "event_step": positive, "limits": limits}),
        &[
            "stem_radius",
            "port_radius",
            "valve_radius",
            "pipe_radius",
            "port_length",
            "head_thickness",
            "pipe_length",
            "lift_min",
            "lift_max",
            "core_cells",
            "radial_cells",
            "core_fraction",
            "port_cells",
            "gap_cells",
            "side_cells",
            "below_cells",
            "layers",
            "transfer",
            "alternate",
            "closed",
            "motion",
            "period",
            "overlap",
            "certificate_step",
            "event_step",
            "limits",
        ],
    );
    let names = json!({"type": "array", "items": {"type": "string"}});
    let axis = json!({"type": "array", "items": number, "minItems": 3, "maxItems": 3});
    let body = input(
        json!({"name": {"type": "string"}, "patches": names, "sliding_patches": names,
               "axis": axis, "motion": law}),
        &["sliding_patches"],
    );
    let bodies = json!({"type": "array", "items": body, "minItems": 1});
    let weights = json!({"oneOf": [
        input(json!({"method": {"const": "rbf"}, "centres": count,
                     "support": positive}), &["centres", "support"]),
        input(json!({"method": {"const": "harmonic"}}), &[]),
        input(json!({"method": {"const": "graded"}, "exponent": positive}), &["exponent"]),
        input(json!({"method": {"const": "biharmonic"}}), &[]),
        input(json!({"method": {"const": "idw"}, "near": positive}), &["near"]),
    ]});
    let mesh = input(
        json!({"case": {"const": "mesh"},
               "meshes": {"type": "array", "minItems": 1, "items": input(
                   json!({"mesh": {"type": "string"}, "rest": number}), &[])},
               "bodies": bodies, "sliding_patches": names, "fixed_patches": names,
               "weights": weights, "period": positive,
               "overlap": {"type": "number", "minimum": 0}, "certificate_step": positive,
               "limits": limits}),
        &[
            "sliding_patches",
            "fixed_patches",
            "weights",
            "period",
            "overlap",
            "certificate_step",
            "limits",
        ],
    );
    let epoch = input(json!({"rest": number, "start": number}), &[]);
    let plan = input(
        json!({"step": positive, "placement": {"enum": ["both_ways", "start"]},
               "max_epoch": positive, "max_meshes": count,
               "epochs": {"type": "array", "minItems": 1, "items": epoch}}),
        &["step", "placement", "max_epoch", "max_meshes", "epochs"],
    );
    let stl = input(
        json!({"case": {"const": "stl"}, "geometry": {"type": "string"},
               "patches": {"type": "string"}, "settings": {"type": "string"},
               "rest": number, "bodies": bodies, "sliding_patches": names,
               "fixed_patches": names, "weights": weights, "period": positive,
               "overlap": {"type": "number", "minimum": 0}, "certificate_step": positive,
               "limits": limits, "plan": plan}),
        &[
            "patches",
            "settings",
            "rest",
            "sliding_patches",
            "fixed_patches",
            "weights",
            "period",
            "overlap",
            "certificate_step",
            "limits",
            "plan",
        ],
    );
    json!({"oneOf": [cylinder, valve, mesh, stl]})
}

/// A repair of `heal.repair`, as `heal.check` gives them in `choices`.
pub(crate) fn heal_repair() -> Value {
    json!({
        "type": "object",
        "properties": {
            "repair": {"enum": ["weld", "remove", "flip", "orient_outward", "fill_hole",
                                "split_non_manifold", "remove_fin", "remove_pieces", "flatten",
                                "repair_intersections"]},
            "tol": {"type": "number", "exclusiveMinimum": 0},
            "fill": {"enum": ["flat", "smooth"]}
        },
        "required": ["repair"],
        "additionalProperties": false
    })
}
