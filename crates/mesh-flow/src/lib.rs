//! The flow space of a CAD part, shared unchanged by KoflCraft and
//! MurmelCraft (FS-01): its openings, each with a reason ([`openings`]);
//! the CAD faces the fluid touches, reached from the openings, with a cap
//! over each and a straight duct where one is asked for ([`space`]).
//!
//! The method works on the faces and edges of the CAD file, not on
//! triangles, so what a person chose holds at every resolution, and the
//! walls of the flow space are the exact CAD faces (FS-07). Several solid
//! parts are joined where they touch ([`mesh_step::assembly`]) and are one
//! part from there on; the gaps between them that are wider than the
//! tolerance of the file are listed ([`gaps`]). The choices are kept in a
//! file one can read and change ([`file`]).

mod cap;
pub mod file;
pub mod gaps;
mod join;
pub mod openings;
mod part;
pub mod space;

pub use file::{
    Domain, FlowFile, Fluid, GapChoice, Kind, Marked, Mesher, NamedWall, Patch, Solid, SourceFile,
    is_flow_file, propose, solid_parts,
};
pub use gaps::{Gap, GapState, gaps};
pub use mesh_step::Vec3;
pub use openings::{Found, Openings, Rank, Void};
pub use part::{Part, Rim, Run, shown_solids, solids};
pub use space::{FlowSpace, Leak, Mixed, Opening, Refusal, Role, Source};
