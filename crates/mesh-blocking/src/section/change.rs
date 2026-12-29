//! Changes of the 2D blocks by hand (PL-23): set the cells of a block,
//! move a corner, split a block or its row, delete one. [`apply`] makes
//! them in a [`Plan`], as `section.set_blocks` does; [`Edited`] is a blocks
//! file open in memory, meshed again with every change.

use mesh_algorithms::mesh2d::given::Given;
use mesh_algorithms::mesh2d::quads;
use mesh_algorithms::mesh2d::{Mesh2, P2};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::blocks::{self, BLOCKS_FORMAT, Proposed};
use super::settings::{Plan, SectionSettings, plan};
use super::{Section, build, invalid};
use crate::{BlockError, ErrorCode};

/// One change of the blocks of a section. Blocks and corners have the
/// numbers of the picture, from 1; every number in one set of changes is
/// that of the blocks before it.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Change {
    /// The cells of a block along its two directions.
    Cells { block: usize, cells: [usize; 2] },
    /// Move a corner by a distance in x and y.
    Move { corner: usize, by: P2 },
    /// Cut a block in two, across the text of the block in the picture or
    /// along it, at a share of its length (the middle when absent); with
    /// `row` through all blocks of the row.
    Split {
        block: usize,
        line: SplitLine,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        at: Option<f64>,
        #[serde(default)]
        row: bool,
    },
    /// Take a block out: free quads in its place.
    Delete { block: usize },
}

/// How the new line of a split runs against the text of the block.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum SplitLine {
    Across,
    Along,
}

/// What a set of changes did; blocks and corners count from 0 here.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Applied {
    /// What the engineer is told.
    pub notes: Vec<String>,
    /// The cells of every block before.
    pub before: Vec<[usize; 2]>,
    /// The block before that every block now is, or is a part of.
    pub of: Vec<usize>,
    /// The blocks whose cells were set.
    pub cells: Vec<(usize, [usize; 2])>,
    pub moves: Vec<Moved>,
    /// The blocks that were cut, those named first and then the rest of
    /// their rows.
    pub cut: Vec<usize>,
    pub deleted: Vec<usize>,
}

/// A corner that was moved.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moved {
    pub corner: usize,
    pub from: P2,
    /// Where it was laid.
    pub to: P2,
}

/// Make changes in the blocks a plan gives; `plan` is not to be used when
/// one of them is refused.
pub fn apply(
    section: &Section,
    plan: &mut Plan,
    changes: &[Change],
) -> Result<Applied, BlockError> {
    let from_1 = |number: usize| {
        number
            .checked_sub(1)
            .ok_or_else(|| invalid("the numbers of the blocks and corners start at 1"))
    };
    let mut done = Applied::default();
    let (mut moves, mut splits) = (Vec::new(), Vec::new());
    for change in changes {
        match *change {
            Change::Cells { block, cells } => done.cells.push((from_1(block)?, cells)),
            Change::Move { corner, by } => moves.push((from_1(corner)?, by)),
            Change::Split {
                block,
                line,
                at,
                row,
            } => splits.push(build::Split {
                block: from_1(block)?,
                direction: usize::from(line == SplitLine::Along),
                share: at.unwrap_or(0.5),
                row,
            }),
            Change::Delete { block } => done.deleted.push(from_1(block)?),
        }
    }
    let Some(given) = &plan.given else {
        return Err(invalid("no blocks are given"));
    };
    let seen: Vec<P2> = given.corners.iter().map(|c| c.seen).collect();
    done.before = (0..given.blocks.len()).map(|b| given.cells(b)).collect();
    done.notes = build::move_corners(section, plan, &moves)?;
    done.notes
        .extend(build::set_cells(section, plan, &done.cells)?);
    if let Some(given) = &plan.given {
        done.moves = moves
            .iter()
            .map(|&(corner, _)| Moved {
                corner,
                from: seen[corner],
                to: given.corners[corner].at,
            })
            .collect();
    }
    done.of = build::split_and_delete(section, plan, &splits, &done.deleted)?;
    done.cut = splits.iter().map(|s| s.block).collect();
    for (k, &b) in done.of.iter().enumerate() {
        if done.of[..k].contains(&b) && !done.cut.contains(&b) {
            done.cut.push(b);
        }
    }
    let renumbered = match (done.deleted.is_empty(), splits.is_empty()) {
        (false, _) => "Corners, and the blocks after a deleted one, have new numbers",
        (true, false) => "Corners have new numbers",
        (true, true) => return Ok(done),
    };
    done.notes
        .push(format!("{renumbered}; look them up in the new picture"));
    Ok(done)
}

/// A file of 2D blocks open in memory, with the mesh of its section.
pub struct Edited {
    pub section: Section,
    settings: SectionSettings,
    /// The blocks the next change starts from: those of the file, which
    /// laid again end up a little beside where they were.
    given: Given,
    /// The bytes of the file, while nothing was changed.
    opened: Option<Vec<u8>>,
    pub mesh: Mesh2,
    /// What the mesh was made of: its blocks with their quads, and the
    /// places with free quads.
    pub made: quads::Report,
    /// The file `koflcraft.section-blocks` of these blocks.
    pub blocks: Proposed,
    /// The report of the mesh, with its quality.
    pub report: Value,
}

impl Edited {
    /// Open the blocks in the bytes of a `blocks.json`, with the bytes of
    /// the `settings.json` beside it, and mesh them.
    pub fn open(bytes: &[u8], settings: &[u8]) -> Result<Self, BlockError> {
        let file: Value = serde_json::from_slice(bytes)
            .map_err(|e| invalid(format!("the blocks file cannot be read: {e}")))?;
        if file["format"] != BLOCKS_FORMAT {
            return Err(BlockError::new(
                ErrorCode::UnsupportedSchema,
                format!("format {} is not {BLOCKS_FORMAT}", file["format"]),
            ));
        }
        let settings = SectionSettings::of_blocks(settings)?;
        let (section, given) = blocks::read(file)?;
        let mut plan = plan(&section, &settings, None)?;
        plan.given = Some(given.clone());
        let made = build::propose(&section, &plan, false)?;
        // the numbers of the picture are those of the file only when every
        // block of the file is there
        let kept = made.made.blocks.as_ref().map_or(0, |b| b.laid.len());
        let has = plan.given.as_ref().map_or(0, |g| g.blocks.len());
        if kept != has {
            return Err(BlockError::new(
                ErrorCode::GenerationFailed,
                format!(
                    "with the settings beside the file only {kept} of its {has} blocks can be laid; write the blocks again with kofl mesh PART PLAN --cells quads --plan"
                ),
            ));
        }
        Ok(Self {
            section,
            settings,
            given,
            opened: Some(bytes.to_vec()),
            mesh: made.mesh,
            made: made.made,
            blocks: made.blocks,
            report: made.report,
        })
    }

    /// The blocks with changes made, meshed again, as writing them with
    /// `section.set_blocks` and opening them gives. Refused, with these
    /// blocks as they were, when a change cannot be made or a block would
    /// no longer be good enough.
    pub fn change(&self, changes: &[Change]) -> Result<(Self, Applied), BlockError> {
        let mut plan = plan(&self.section, &self.settings, None)?;
        plan.given = Some(self.given.clone());
        let done = apply(&self.section, &mut plan, changes)?;
        let made = build::propose(&self.section, &plan, true)?;
        let (section, given) = blocks::read(made.blocks.file.clone())?;
        let laid = Self {
            section,
            settings: self.settings.clone(),
            given,
            opened: None,
            mesh: made.mesh,
            made: made.made,
            blocks: made.blocks,
            report: made.report,
        };
        Ok((laid, done))
    }

    /// Where a corner (its number from 0) lies in the picture: a move is
    /// counted from here.
    pub fn corner(&self, corner: usize) -> Option<P2> {
        self.given.corners.get(corner).map(|c| c.seen)
    }

    /// The bytes of the blocks file, as `kofl` writes it.
    pub fn text(&self) -> Result<Vec<u8>, BlockError> {
        if let Some(bytes) = &self.opened {
            return Ok(bytes.clone());
        }
        serde_json::to_vec_pretty(&self.blocks.file)
            .map_err(|e| BlockError::new(ErrorCode::SerializationFailed, e))
    }
}
