//! Size control (GRD-01 to GRD-03, GRD-05): the size field of the polyhedral
//! mesher's grading, and the weighted wall sizes of the remesh, scaffold and
//! shells.

mod field;
#[cfg(test)]
#[path = "../../../../test-fixtures/shapes.rs"]
pub(crate) mod shapes;
pub mod surface;
pub mod thickness;

pub use field::{Frame, Shape, SizeField, SizeSource, SizingError, SourceKind};
