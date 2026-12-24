//! Porous structures for KoflCraft and MurmelCraft (PS-01 to PS-56 in
//! `docs/requirements.md`, design in `docs/porous.md`): every structure
//! is a generator that gives a solid field, below zero in the walls and
//! above zero in the flow passages, in its own lattice frame.
//!
//! Stage 1 holds the field core: TPMS lattices (nine types and your own
//! formula, as sheet, network or surface), straight-channel honeycombs
//! (square, rectangle, hexagon, triangle, by cpsi or pitch, wall in mil
//! or file units, channel fillets), the `koflcraft.porous` file 1.0, and
//! the periodic unit cell: a closed triangle surface of the solid with
//! its numbers. Meshing follows in the later stages.
//!
//! The housing (file 1.1, `housing`): a closed surface read from STL or
//! STEP by the caller, its ports, what of its inside a zone fills, how
//! the structure is joined to its wall, and the two fused to one closed
//! solid with a report on its passages (`fused`).
//!
//! Grading (file 1.2, `grade`): walls and cells that change across the
//! part by profiles, formulas and distances, cells round an axis, and one
//! TPMS type that turns into another. `phase` finds the phases that give
//! the cells their sizes, `lattice` evaluates a zone with them.
//!
//! `wgsl` gives the same field as WGSL for MurmelCraft's GPU preview.
//!
//! The crate is shared (layer 0): it depends on `serde` and `toml` only
//! and does no file access; the tools in `mesh-tools` read and write.

#![forbid(unsafe_code)]

pub mod body;
pub mod cell;
pub mod dual;
pub mod expr;
pub mod file;
pub mod frame;
pub mod fused;
pub mod grade;
pub mod honeycomb;
pub mod housing;
pub mod lattice;
pub mod phase;
pub mod tpms;
pub mod unit;
pub mod wgsl;

pub use body::{Body, Opening};
pub use cell::{Grid, Surface};
pub use expr::{Formula, FormulaError};
pub use file::{
    FORMAT, FORMAT_VERSION, GRADE_VERSION, Generator, HOUSING_VERSION, Issue, PorousFile,
    Structure, Units, Zone, check, parse, read, starter, write,
};
pub use frame::Frame;
pub use fused::{BodyReport, BodyRequest, FusedBody, fused_body, plan_body};
pub use grade::{
    BlendSpec, Combine, CurvesSpec, CylindricalSpec, DatumSpec, FormulaSpec, Grade, GradeChange,
    GradeSpec, ProfileSpec,
};
pub use honeycomb::{CellShape, Honeycomb, HoneycombNumbers};
pub use housing::{
    HouseOptions, Housed, Housing, HousingError, HousingSpec, Join, JoinSpec, Kind, Passage,
    PortSpec, Shell, house, seen_from,
};
pub use lattice::{GradeReport, Lattice, Walls};
pub use phase::Region;
pub use tpms::{Form, Tpms, TpmsType};
pub use unit::{CellError, CellReport, CellRequest, UnitCell, plan, unit_cell};
