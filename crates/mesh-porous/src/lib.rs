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
//! its numbers. Grading, housings, joins, ports and meshing follow in the
//! later stages.
//!
//! `wgsl` gives the same field as WGSL for MurmelCraft's GPU preview.
//!
//! The crate is shared (layer 0): it depends on `serde` and `toml` only
//! and does no file access; the tools in `mesh-tools` read and write.

#![forbid(unsafe_code)]

pub mod cell;
pub mod dual;
pub mod expr;
pub mod file;
pub mod frame;
pub mod honeycomb;
pub mod tpms;
pub mod unit;
pub mod wgsl;

pub use cell::{Grid, Surface};
pub use expr::{Formula, FormulaError};
pub use file::{
    FORMAT, FORMAT_VERSION, Generator, Issue, PorousFile, Structure, Units, Zone, check, parse,
    read, starter, write,
};
pub use frame::Frame;
pub use honeycomb::{CellShape, Honeycomb, HoneycombNumbers};
pub use tpms::{Form, Tpms, TpmsType};
pub use unit::{CellError, CellReport, CellRequest, UnitCell, plan, unit_cell};
