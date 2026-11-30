//! The size sources of `size` in mesh settings as typed, named inputs
//! (GRD-01 to GRD-03, GRD-05): datum objects and coordinate regions, in
//! named frames.

use mesh_algorithms::sizing::{Frame, Shape, SizeField, SizeSource, SourceKind};
use serde::{Deserialize, Serialize};

use crate::artifact::{Point, vector};
use crate::{EngineError, ErrorCode};

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SizeFieldConfig {
    /// The smallest cell size anywhere.
    pub min_size: f64,
    /// The largest cell size, also the size where no source applies.
    pub max_size: f64,
    /// The largest size ratio of neighbouring cells the field allows (> 1);
    /// it bounds the field's slope by `gradation - 1`.
    pub gradation: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub frames: Vec<FrameConfig>,
    #[serde(default)]
    pub sources: Vec<SourceConfig>,
}

/// A named coordinate system: `z = x_axis × y_axis`, with `y_axis` made
/// normal to `x_axis`.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FrameConfig {
    pub name: String,
    pub origin: Point,
    pub x_axis: Point,
    pub y_axis: Point,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SourceConfig {
    /// GRD-02: a size near an object, growing away from it.
    Datum {
        name: String,
        shape: ShapeConfig,
        size: f64,
        #[serde(default)]
        distance: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        growth: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        frame: Option<String>,
    },
    /// GRD-03: a size inside coordinate bounds (box, slab or cylinder).
    Region {
        name: String,
        shape: ShapeConfig,
        size: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        frame: Option<String>,
    },
}

impl SourceConfig {
    pub fn name(&self) -> &str {
        match self {
            Self::Datum { name, .. } | Self::Region { name, .. } => name,
        }
    }

    /// The frame the source is given in, when not global.
    pub fn frame(&self) -> Option<&str> {
        match self {
            Self::Datum { frame, .. } | Self::Region { frame, .. } => frame.as_deref(),
        }
    }

    /// The target size of the source.
    pub fn size(&self) -> f64 {
        match self {
            Self::Datum { size, .. } | Self::Region { size, .. } => *size,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Axis {
    X,
    Y,
    Z,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum ShapeConfig {
    Point {
        point: Point,
    },
    Segment {
        start: Point,
        end: Point,
    },
    Plane {
        point: Point,
        normal: Point,
    },
    Box {
        min: Point,
        max: Point,
    },
    Slab {
        axis: Axis,
        min: f64,
        max: f64,
    },
    Sphere {
        centre: Point,
        radius: f64,
    },
    Cylinder {
        start: Point,
        end: Point,
        radius: f64,
    },
    Cone {
        start: Point,
        end: Point,
        start_radius: f64,
        end_radius: f64,
    },
}

impl ShapeConfig {
    fn shape(&self) -> Shape {
        match *self {
            Self::Point { point } => Shape::Point(vector(point)),
            Self::Segment { start, end } => Shape::Segment {
                start: vector(start),
                end: vector(end),
            },
            Self::Plane { point, normal } => Shape::Plane {
                point: vector(point),
                normal: vector(normal),
            },
            Self::Box { min, max } => Shape::Box {
                min: vector(min),
                max: vector(max),
            },
            Self::Slab { axis, min, max } => Shape::Slab {
                axis: axis as usize,
                min,
                max,
            },
            Self::Sphere { centre, radius } => Shape::Sphere {
                centre: vector(centre),
                radius,
            },
            Self::Cylinder { start, end, radius } => Shape::Frustum {
                start: vector(start),
                end: vector(end),
                start_radius: radius,
                end_radius: radius,
            },
            Self::Cone {
                start,
                end,
                start_radius,
                end_radius,
            } => Shape::Frustum {
                start: vector(start),
                end: vector(end),
                start_radius,
                end_radius,
            },
        }
    }
}

impl SizeFieldConfig {
    /// The size field of the datum objects and coordinate regions.
    pub fn field(&self) -> Result<SizeField, EngineError> {
        let invalid = |message: String| EngineError::new(ErrorCode::InvalidSizeField, message);
        let mut frames: Vec<(&str, Frame)> = vec![("global", Frame::GLOBAL)];
        for frame in &self.frames {
            if frames.iter().any(|(name, _)| *name == frame.name) {
                return Err(invalid(format!("frame {} is defined twice", frame.name)));
            }
            let built = Frame::new(
                vector(frame.origin),
                vector(frame.x_axis),
                vector(frame.y_axis),
            )
            .ok_or_else(|| {
                invalid(format!(
                    "frame {} needs finite, nonparallel axes",
                    frame.name
                ))
            })?;
            frames.push((&frame.name, built));
        }
        let find = |name: &Option<String>| {
            let name = name.as_deref().unwrap_or("global");
            frames
                .iter()
                .find(|(n, _)| *n == name)
                .map(|(_, f)| *f)
                .ok_or_else(|| invalid(format!("unknown frame {name}")))
        };
        let mut sources = Vec::with_capacity(self.sources.len());
        for source in &self.sources {
            sources.push(match source {
                SourceConfig::Datum {
                    name,
                    shape,
                    size,
                    distance,
                    growth,
                    frame,
                } => SizeSource {
                    name: name.clone(),
                    kind: SourceKind::Datum,
                    shape: shape.shape(),
                    frame: find(frame)?,
                    size: *size,
                    distance: *distance,
                    growth: *growth,
                },
                SourceConfig::Region {
                    name,
                    shape,
                    size,
                    frame,
                } => {
                    if !matches!(
                        shape,
                        ShapeConfig::Box { .. }
                            | ShapeConfig::Slab { .. }
                            | ShapeConfig::Cylinder { .. }
                    ) {
                        return Err(invalid(format!(
                            "region {name} must be a box, slab or cylinder; use a datum for other shapes"
                        )));
                    }
                    SizeSource {
                        name: name.clone(),
                        kind: SourceKind::Region,
                        shape: shape.shape(),
                        frame: find(frame)?,
                        size: *size,
                        distance: 0.0,
                        growth: None,
                    }
                }
            });
        }
        SizeField::new(sources, self.min_size, self.max_size, self.gradation)
            .map_err(|error| invalid(error.to_string()))
    }
}
