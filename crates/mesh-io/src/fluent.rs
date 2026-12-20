//! Reader for ANSYS Fluent mesh files (`.msh`, ASCII sections).
//!
//! Written from the public description of the format (Fluent User's Guide,
//! appendix "Mesh file format") and from sample files: a file is a list of
//! parenthesised sections `(index (header) (body))`. Numbers in headers and
//! bodies are hexadecimal, except the zone sections (39, 45), whose zone
//! ids are decimal. Only what a finite-volume mesh needs is read:
//!
//! - 10 nodes: `(10 (zone first last type nd) (x y z ...))`;
//! - 12 cells: `(12 (zone first last type element-type))`, the body only
//!   for mixed zones (cell types are not needed: cells are made of faces);
//! - 13 faces: `(13 (zone first last bc-type face-type) (n0 n1 .. c0 c1))`
//!   with a leading node count on every line of a mixed (0) or polygon (5)
//!   zone, `c1 = 0` on the boundary;
//! - 18 periodic face pairs: `(18 (first last zone shadow-zone) (f s ...))`;
//! - 39 / 45 zone names: `(39 (id type name) ())`.
//!
//! Binary sections (`2000 + i` single, `3000 + i` double precision) are the
//! binary forms of the text sections: the header in text, the numbers as
//! little-endian 32-bit integers and 32- or 64-bit reals, closed by the
//! words `End of Binary Section`. Every other section is skipped.
//!
//! Names, roles and warnings follow the readers of MurmelCraft
//! (`murmel-mesh`) and FoehnCraft (`foehncraft-mesh`) so the three read a
//! file alike: a zone without a name section is `zone<id>`, one unnamed
//! cell zone is `fluid`, the role comes from the type for walls and
//! symmetry, else from the name, else from the type for inlets and
//! outlets. Unlike them, the periodic face pairs (section 18) are kept,
//! for [`FluentMesh::periodic`]. Zone ids in name sections are read as
//! decimal numbers: the sample files name cell zone 0xd as 13.

use std::fmt;

use mesh_core::geometry::Vec3;

use crate::handoff::{HandoffError, HandoffMesh, Patch, PatchRole, handoff_name};

/// Why a file could not be read.
#[derive(Debug, Clone, PartialEq)]
pub struct FluentError(pub String);

impl fmt::Display for FluentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for FluentError {}

impl From<HandoffError> for FluentError {
    fn from(e: HandoffError) -> Self {
        Self(e.0)
    }
}

fn fail<T>(message: impl Into<String>) -> Result<T, FluentError> {
    Err(FluentError(message.into()))
}

/// A face zone as the file gives it.
#[derive(Clone, Debug, PartialEq)]
pub struct FaceZone {
    pub id: usize,
    /// Fluent's boundary-condition code (2 interior, 3 wall, 10 velocity
    /// inlet, 36 outflow, 12 periodic, 8 periodic shadow, 24 interface, ...).
    pub bc: usize,
    pub name: Option<String>,
    /// The zone type a name section gives (`wall`, `velocity-inlet`, ...).
    pub kind: Option<String>,
    /// Faces of the zone (indices into [`FluentMesh::c0`]).
    pub faces: std::ops::Range<usize>,
}

impl FaceZone {
    /// The name of Fluent's boundary-condition code.
    pub fn bc_name(&self) -> &'static str {
        bc_name(self.bc)
    }

    /// A zone whose faces lie between two cells.
    pub fn is_interior(&self) -> bool {
        self.bc == 2
    }
}

/// The name of a Fluent boundary-condition code.
pub fn bc_name(bc: usize) -> &'static str {
    match bc {
        2 => "interior",
        3 => "wall",
        4 => "pressure-inlet",
        5 => "pressure-outlet",
        7 => "symmetry",
        8 => "periodic-shadow",
        9 => "pressure-far-field",
        10 => "velocity-inlet",
        12 => "periodic",
        14 => "fan",
        20 => "mass-flow-inlet",
        24 => "interface",
        31 => "parent",
        36 => "outflow",
        37 => "axis",
        _ => "unknown",
    }
}

/// A cell zone as the file gives it.
#[derive(Clone, Debug, PartialEq)]
pub struct CellZone {
    pub id: usize,
    pub name: Option<String>,
    /// Cells of the zone, from 0.
    pub cells: std::ops::Range<usize>,
}

/// A Fluent mesh: points, faces with their two cells, zones.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FluentMesh {
    pub points: Vec<Vec3>,
    face_offsets: Vec<usize>,
    face_nodes: Vec<usize>,
    /// The cell on the side the face's right-hand normal points away from
    /// is not fixed by every writer: the reader keeps c0 and c1 as given,
    /// from 0; `c1` is `None` on the boundary.
    pub c0: Vec<usize>,
    pub c1: Vec<Option<usize>>,
    pub face_zones: Vec<FaceZone>,
    pub cell_zones: Vec<CellZone>,
    pub cells: usize,
    /// Periodic face pairs (face, shadow face), from 0.
    pub periodic: Vec<(usize, usize)>,
}

impl FluentMesh {
    pub fn face_count(&self) -> usize {
        self.c0.len()
    }

    /// The nodes of face `f`, from 0.
    pub fn face(&self, f: usize) -> &[usize] {
        &self.face_nodes[self.face_offsets[f]..self.face_offsets[f + 1]]
    }

    /// The zone name, or `zone<id>` (MurmelCraft's and FoehnCraft's rule).
    pub fn face_zone_name(&self, z: usize) -> String {
        let zone = &self.face_zones[z];
        zone.name
            .clone()
            .unwrap_or_else(|| format!("zone{}", zone.id))
    }

    /// The zone type: from its name section, else from its boundary code.
    pub fn face_zone_kind(&self, z: usize) -> String {
        let zone = &self.face_zones[z];
        zone.kind
            .clone()
            .unwrap_or_else(|| zone.bc_name().to_string())
    }

    /// The cell zone name: its name, `fluid` for one unnamed zone, else
    /// `zone<id>` (MurmelCraft's and FoehnCraft's rule).
    pub fn cell_zone_name(&self, z: usize) -> String {
        let zone = &self.cell_zones[z];
        zone.name.clone().unwrap_or_else(|| {
            if self.cell_zones.len() == 1 {
                "fluid".to_string()
            } else {
                format!("zone{}", zone.id)
            }
        })
    }

    /// What a reader of the same file in MurmelCraft or FoehnCraft warns
    /// about (MESH030): zones that are not interior with faces between two
    /// cells (read as interior faces), and periodic zones.
    pub fn warnings(&self) -> Vec<String> {
        let mut w = Vec::new();
        for (z, zone) in self.face_zones.iter().enumerate() {
            if !zone.is_interior() && zone.faces.clone().any(|f| self.c1[f].is_some()) {
                w.push(format!(
                    "zone '{}' has faces between two cells (a baffle or interface): they are interior faces",
                    self.face_zone_name(z)
                ));
            }
        }
        if !self.periodic.is_empty() {
            w.push(format!(
                "the file pairs {} periodic faces; mesh.connect welds them for copies, elsewhere periodic zones are ordinary patches",
                self.periodic.len()
            ));
        }
        w
    }

    /// Multiply every coordinate by `scale`.
    pub fn scale(&mut self, scale: f64) {
        for p in &mut self.points {
            *p = *p * scale;
        }
    }

    /// Turn every ring so that its right-hand normal points away from its
    /// `c0`, the hand-off's rule (owner to neighbour). Writers differ in
    /// the side they wind faces to; the sign of the volume the boundary
    /// encloses (Σ x·S / 3 over the faces wound away from c0) tells which.
    /// Returns whether the rings were turned.
    pub fn orient(&mut self) -> bool {
        let mut v3 = 0.0;
        let origin = self.points.first().copied().unwrap_or(Vec3::ZERO);
        for f in 0..self.face_count() {
            if self.c1[f].is_some() {
                continue;
            }
            let ring = self.face(f);
            let mut c = Vec3::ZERO;
            for &v in ring {
                c = c + self.points[v];
            }
            let c = c * (1.0 / ring.len() as f64) - origin;
            let mut a = Vec3::ZERO;
            for (k, &v) in ring.iter().enumerate() {
                let w = ring[(k + 1) % ring.len()];
                a = a + (self.points[v] - origin).cross(self.points[w] - origin);
            }
            v3 += c.dot(a) * 0.5;
        }
        if v3 >= 0.0 {
            return false;
        }
        for f in 0..self.face_count() {
            let (a, b) = (self.face_offsets[f], self.face_offsets[f + 1]);
            self.face_nodes[a..b].reverse();
        }
        true
    }

    /// The hand-off mesh: one patch per boundary zone (interior zones
    /// joined), one zone per cell zone. The role comes from the zone name
    /// when it says inlet, outlet, wall or symmetry, else from Fluent's
    /// boundary type; periodic and interface zones get no role (a periodic
    /// pair needs its motion, which the file does not give). Call
    /// [`Self::orient`] first.
    pub fn to_handoff(&self) -> Result<HandoffMesh, FluentError> {
        let mut zone_of_cell = vec![usize::MAX; self.cells];
        for (z, zone) in self.cell_zones.iter().enumerate() {
            for c in zone.cells.clone() {
                zone_of_cell[c] = z;
            }
        }
        if zone_of_cell.contains(&usize::MAX) {
            return fail("a cell belongs to no cell zone");
        }
        let mut patch_of_zone = vec![usize::MAX; self.face_zones.len()];
        let mut patches: Vec<Patch> = Vec::new();
        let mut used = std::collections::HashSet::new();
        for (z, zone) in self.face_zones.iter().enumerate() {
            if zone.is_interior() || zone.faces.is_empty() {
                continue;
            }
            let source = self.face_zone_name(z);
            let mut name = handoff_name(&source);
            let mut k = 1;
            while !used.insert(name.clone()) {
                k += 1;
                name = format!("{}_{k}", handoff_name(&source));
            }
            patch_of_zone[z] = patches.len();
            patches.push(Patch {
                source_name: (name != source).then_some(source.clone()),
                role: role_of(&self.face_zone_kind(z), &source),
                name,
            });
        }
        let mut b = FaceLists::default();
        for f in 0..self.face_count() {
            if let Some(c1) = self.c1[f] {
                b.interior(self.face(f), self.c0[f], c1);
            }
        }
        for (z, zone) in self.face_zones.iter().enumerate() {
            for f in zone.faces.clone() {
                if self.c1[f].is_none() {
                    if patch_of_zone[z] == usize::MAX {
                        return fail(format!(
                            "face {} of the interior zone {} has one cell",
                            f + 1,
                            zone.id
                        ));
                    }
                    b.boundary(self.face(f), self.c0[f], patch_of_zone[z]);
                }
            }
        }
        let zones = (0..self.cell_zones.len())
            .map(|z| handoff_name(&self.cell_zone_name(z)))
            .collect();
        Ok(b.finish(self.points.clone(), zone_of_cell, zones, patches)?)
    }
}

/// Changes to [`FaceLists`] (see [`FaceLists::edit`]).
#[derive(Default)]
pub struct FaceEdits {
    /// Interior face → its new ring (as long as the old one or longer).
    pub interior: std::collections::HashMap<usize, Vec<usize>>,
    /// Boundary face → its new ring.
    pub boundary: std::collections::HashMap<usize, Vec<usize>>,
    /// Boundary faces taken away.
    pub drop_boundary: std::collections::HashSet<usize>,
    /// Interior faces added: ring (wound from owner to neighbour), owner,
    /// neighbour.
    pub add_interior: Vec<(Vec<usize>, usize, usize)>,
}

/// Faces collected for [`HandoffMesh::from_faces`]: all interior faces
/// first, then the boundary faces.
#[derive(Default)]
pub struct FaceLists {
    interior: (Vec<usize>, Vec<usize>, Vec<usize>, Vec<usize>),
    boundary: (Vec<usize>, Vec<usize>, Vec<usize>, Vec<usize>),
}

impl FaceLists {
    /// A face wound from `owner` to `neighbour`.
    pub fn interior(&mut self, ring: &[usize], owner: usize, neighbour: usize) {
        let l = &mut self.interior;
        l.0.extend_from_slice(ring);
        l.1.push(l.0.len());
        l.2.push(owner);
        l.3.push(neighbour);
    }

    /// A face wound out of `cell`, on `patch`.
    pub fn boundary(&mut self, ring: &[usize], cell: usize, patch: usize) {
        let l = &mut self.boundary;
        l.0.extend_from_slice(ring);
        l.1.push(l.0.len());
        l.2.push(cell);
        l.3.push(patch);
    }

    /// Renumber every node (after nodes were welded).
    pub fn map_nodes(&mut self, f: impl Fn(usize) -> usize) {
        for a in self.interior.0.iter_mut().chain(self.boundary.0.iter_mut()) {
            *a = f(*a);
        }
    }

    pub fn interior_count(&self) -> usize {
        self.interior.2.len()
    }

    pub fn boundary_count(&self) -> usize {
        self.boundary.2.len()
    }

    /// Which of `n` nodes a face names.
    pub fn used_nodes(&self, n: usize) -> Vec<bool> {
        let mut used = vec![false; n];
        for &a in self.interior.0.iter().chain(&self.boundary.0) {
            if let Some(u) = used.get_mut(a) {
                *u = true;
            }
        }
        used
    }

    /// The ring of interior face `k`.
    pub fn interior_ring(&self, k: usize) -> &[usize] {
        let l = &self.interior;
        let start = if k == 0 { 0 } else { l.1[k - 1] };
        &l.0[start..l.1[k]]
    }

    /// The ring, cell and patch of boundary face `k`.
    pub fn boundary_face(&self, k: usize) -> (&[usize], usize, usize) {
        let l = &self.boundary;
        let start = if k == 0 { 0 } else { l.1[k - 1] };
        (&l.0[start..l.1[k]], l.2[k], l.3[k])
    }

    /// Apply `edits`: new rings of interior and boundary faces (a ring
    /// may only grow, by nodes put into its edges), boundary faces taken
    /// away, interior faces added at the end, and the patch of every
    /// boundary face renumbered by `patch_map`. The interior rings grow in
    /// place, from the back, so the large lists are not copied.
    pub fn edit(&mut self, edits: FaceEdits, patch_map: &[usize]) {
        let FaceEdits {
            interior,
            boundary,
            drop_boundary,
            add_interior,
        } = edits;
        let l = &mut self.interior;
        let old_end = |l: &(Vec<usize>, Vec<usize>, Vec<usize>, Vec<usize>), k: usize| {
            (if k == 0 { 0 } else { l.1[k - 1] }, l.1[k])
        };
        let mut extra = 0usize;
        for (&k, ring) in &interior {
            let (s, e) = old_end(l, k);
            assert!(ring.len() >= e - s, "an interior ring may only grow");
            extra += ring.len() - (e - s);
        }
        if extra > 0 {
            let len = l.0.len();
            l.0.resize(len + extra, 0);
            let mut shift = extra;
            let mut edited: Vec<usize> = interior.keys().copied().collect();
            edited.sort_unstable();
            // move the run of faces after each edited face, then the face
            let mut tail_end = len; // old end of the run not moved yet
            for &k in edited.iter().rev() {
                let (s, e) = old_end(l, k);
                // faces k+1.. up to tail_end move by `shift`
                if shift > 0 && tail_end > e {
                    l.0.copy_within(e..tail_end, e + shift);
                    let first = k + 1;
                    for end in &mut l.1[first..] {
                        if *end > tail_end {
                            break;
                        }
                        *end += shift;
                    }
                }
                let ring = &interior[&k];
                let grow = ring.len() - (e - s);
                shift -= grow;
                l.0[s + shift..s + shift + ring.len()].copy_from_slice(ring);
                l.1[k] = s + shift + ring.len();
                tail_end = s;
            }
            debug_assert_eq!(shift, 0);
        }
        for (ring, owner, neighbour) in add_interior {
            l.0.extend_from_slice(&ring);
            l.1.push(l.0.len());
            l.2.push(owner);
            l.3.push(neighbour);
        }
        // the boundary faces are few: build them again
        let old = std::mem::take(&mut self.boundary);
        let count = old.2.len();
        for k in 0..count {
            if drop_boundary.contains(&k) {
                continue;
            }
            let start = if k == 0 { 0 } else { old.1[k - 1] };
            let ring = boundary
                .get(&k)
                .map_or(&old.0[start..old.1[k]], |r| r.as_slice());
            let b = &mut self.boundary;
            b.0.extend_from_slice(ring);
            b.1.push(b.0.len());
            b.2.push(old.2[k]);
            b.3.push(patch_map[old.3[k]]);
        }
    }

    /// The hand-off mesh of the faces.
    pub fn finish(
        self,
        points: Vec<Vec3>,
        cell_zone: Vec<usize>,
        zones: Vec<String>,
        patches: Vec<Patch>,
    ) -> Result<HandoffMesh, HandoffError> {
        let (mut nodes, mut ends, mut owner, neighbour) = self.interior;
        let (bnodes, bends, bowner, bpatch) = self.boundary;
        let base = nodes.len();
        nodes.extend_from_slice(&bnodes);
        drop(bnodes);
        ends.extend(bends.into_iter().map(|e| e + base));
        owner.extend_from_slice(&bowner);
        let mut offsets = Vec::with_capacity(ends.len() + 1);
        offsets.push(0);
        offsets.extend_from_slice(&ends);
        drop(ends);
        HandoffMesh::from_faces(
            points, offsets, nodes, owner, neighbour, bpatch, cell_zone, zones, patches,
        )
    }
}

/// The role of a face zone, MurmelCraft's rule: `wall` and `symmetry`
/// (and `axis`) by its type; else by its name (inlet, outlet, wall,
/// symmetry, interface in the name); else the inlets and outlets by type.
pub fn role_of(kind: &str, name: &str) -> PatchRole {
    match kind {
        "wall" => return PatchRole::Wall,
        "symmetry" | "axis" => return PatchRole::Symmetry,
        _ => {}
    }
    match PatchRole::from_name(name) {
        PatchRole::Unspecified => {}
        role => return role,
    }
    if kind.contains("inlet") || kind.contains("intake") {
        PatchRole::Inlet
    } else if kind.contains("outlet") || kind == "outflow" || kind.contains("exhaust") {
        PatchRole::Outlet
    } else if kind == "interface" {
        PatchRole::Interface
    } else {
        PatchRole::Unspecified
    }
}

struct Scan<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Scan<'a> {
    fn skip_ws(&mut self) {
        while self.i < self.b.len() && self.b[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.b.get(self.i).copied()
    }

    fn expect(&mut self, c: u8) -> Result<(), FluentError> {
        if self.peek() == Some(c) {
            self.i += 1;
            Ok(())
        } else {
            fail(format!(
                "expected '{}' at byte {}, found {:?}",
                c as char,
                self.i,
                self.b.get(self.i).map(|&x| x as char)
            ))
        }
    }

    fn word(&mut self) -> &'a [u8] {
        self.skip_ws();
        let s = self.i;
        while self.i < self.b.len() {
            let c = self.b[self.i];
            if c.is_ascii_whitespace() || c == b'(' || c == b')' {
                break;
            }
            self.i += 1;
        }
        &self.b[s..self.i]
    }

    fn hex(&mut self) -> Result<usize, FluentError> {
        let w = self.word();
        let s = std::str::from_utf8(w).unwrap_or("");
        usize::from_str_radix(s, 16).or_else(|_| {
            fail(format!(
                "expected a hexadecimal number at byte {}, found {s:?}",
                self.i
            ))
        })
    }

    fn dec(&mut self) -> Result<usize, FluentError> {
        let w = self.word();
        let s = std::str::from_utf8(w).unwrap_or("");
        s.parse()
            .or_else(|_| fail(format!("expected a number at byte {}, found {s:?}", self.i)))
    }

    fn float(&mut self) -> Result<f64, FluentError> {
        let w = self.word();
        let s = std::str::from_utf8(w).unwrap_or("");
        s.parse().or_else(|_| {
            fail(format!(
                "expected a coordinate at byte {}, found {s:?}",
                self.i
            ))
        })
    }

    /// Skip to the parenthesis that closes the one just opened, past
    /// quoted strings.
    fn skip_balanced(&mut self) -> Result<(), FluentError> {
        let mut depth = 1usize;
        let mut quoted = false;
        while self.i < self.b.len() {
            let c = self.b[self.i];
            self.i += 1;
            match c {
                b'"' => quoted = !quoted,
                b'(' if !quoted => depth += 1,
                b')' if !quoted => {
                    depth -= 1;
                    if depth == 0 {
                        return Ok(());
                    }
                }
                _ => {}
            }
        }
        fail("the file ends inside a section")
    }

    /// The header's words, up to its closing parenthesis.
    fn header(&mut self) -> Result<Vec<&'a [u8]>, FluentError> {
        self.expect(b'(')?;
        let mut words = Vec::new();
        loop {
            match self.peek() {
                Some(b')') => {
                    self.i += 1;
                    return Ok(words);
                }
                Some(b'(') => {
                    self.i += 1;
                    self.skip_balanced()?;
                }
                None => return fail("the file ends inside a header"),
                _ => words.push(self.word()),
            }
        }
    }
}

/// How the numbers of a section body are written: text (hexadecimal
/// integers), or little-endian binary with 32-bit integers and 32-bit
/// (sections 20xx) or 64-bit (30xx) reals.
#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Text,
    Bin32,
    Bin64,
}

impl Scan<'_> {
    fn int(&mut self, mode: Mode) -> Result<usize, FluentError> {
        if mode == Mode::Text {
            return self.hex();
        }
        let Some(b) = self.b.get(self.i..self.i + 4) else {
            return fail("the file ends inside a binary section");
        };
        self.i += 4;
        let v = i32::from_le_bytes([b[0], b[1], b[2], b[3]]);
        usize::try_from(v).or_else(|_| fail(format!("a negative number {v} in a binary section")))
    }

    fn real(&mut self, mode: Mode) -> Result<f64, FluentError> {
        match mode {
            Mode::Text => self.float(),
            Mode::Bin32 => {
                let Some(b) = self.b.get(self.i..self.i + 4) else {
                    return fail("the file ends inside a binary section");
                };
                self.i += 4;
                Ok(f32::from_le_bytes([b[0], b[1], b[2], b[3]]) as f64)
            }
            Mode::Bin64 => {
                let Some(b) = self.b.get(self.i..self.i + 8) else {
                    return fail("the file ends inside a binary section");
                };
                self.i += 8;
                let mut a = [0u8; 8];
                a.copy_from_slice(b);
                Ok(f64::from_le_bytes(a))
            }
        }
    }

    /// The opening parenthesis of a body; binary data starts right after.
    fn open_body(&mut self) -> Result<(), FluentError> {
        self.expect(b'(')
    }

    /// The end of a body: `)` after text, the words `End of Binary
    /// Section NNNN` and `)` after binary data.
    fn close_body(&mut self, mode: Mode) -> Result<(), FluentError> {
        if mode == Mode::Text {
            return self.expect(b')');
        }
        let rest = &self.b[self.i..];
        let Some(k) = rest.iter().position(|&c| c == b')') else {
            return fail("a binary section is not closed");
        };
        if rest[..k].contains(&b'(') {
            return fail("a binary section holds more data than its header says");
        }
        self.i += k + 1;
        Ok(())
    }
}

/// Bytes a body of `count` numbers of `size` bytes (binary) or of at
/// least two characters (text) needs: a declared count is checked against
/// the file before anything is allocated.
fn declared(
    count: usize,
    size: usize,
    mode: Mode,
    left: usize,
    what: &str,
) -> Result<(), FluentError> {
    let per = if mode == Mode::Text { 2 } else { size };
    if count.saturating_mul(per) > left {
        return fail(format!(
            "{what}: {count} declared, more than the file holds"
        ));
    }
    Ok(())
}

fn hex_of(w: &[u8]) -> Result<usize, FluentError> {
    let s = std::str::from_utf8(w).unwrap_or("");
    usize::from_str_radix(s, 16)
        .or_else(|_| fail(format!("expected a hexadecimal number, found {s:?}")))
}

/// Read a Fluent ASCII mesh file.
pub fn read_fluent(bytes: &[u8]) -> Result<FluentMesh, FluentError> {
    let mut s = Scan { b: bytes, i: 0 };
    let mut m = FluentMesh {
        face_offsets: vec![0],
        ..Default::default()
    };
    let mut dims = 3;
    let mut names: Vec<(usize, String, String)> = Vec::new();
    // faces are stored in file order; their file indices map through this
    let mut face_index: Vec<(usize, usize, usize)> = Vec::new(); // (first, last, start)
    let mut periodic_raw: Vec<(usize, usize)> = Vec::new();
    let mut declared_points = 0;
    while let Some(c) = s.peek() {
        if c != b'(' {
            return fail(format!("expected a section at byte {}", s.i));
        }
        s.i += 1;
        let raw = s.dec()?;
        let (index, mode, real) = match raw {
            2000..=2999 => (raw - 2000, Mode::Bin32, 4),
            3000..=3999 => (raw - 3000, Mode::Bin64, 8),
            r => (r, Mode::Text, 2),
        };
        let left = bytes.len().saturating_sub(s.i);
        match (index, raw >= 2000) {
            (2, false) => {
                dims = s.dec()?;
                s.expect(b')')?;
            }
            (10, _) => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                if v.len() < 3 {
                    return fail("a node section header has fewer than 3 numbers");
                }
                let (zone, first, last) = (v[0], v[1], v[2]);
                if zone == 0 {
                    if last > bytes.len() / 6 {
                        return fail(format!(
                            "{last} nodes declared in a file of {} bytes",
                            bytes.len()
                        ));
                    }
                    declared_points = last;
                    m.points.resize(last, Vec3::ZERO);
                    if s.peek() == Some(b'(') {
                        s.i += 1;
                        s.skip_balanced()?;
                    }
                    s.expect(b')')?;
                    continue;
                }
                let nd = v.get(4).copied().unwrap_or(dims);
                if first == 0 || last < first {
                    return fail(format!("node zone {zone} declares nodes {first} to {last}"));
                }
                declared((last - first + 1) * nd, real, mode, left, "nodes")?;
                if m.points.len() < last {
                    m.points.resize(last, Vec3::ZERO);
                }
                s.open_body()?;
                for k in first..=last {
                    let x = s.real(mode)?;
                    let y = s.real(mode)?;
                    let z = if nd == 3 { s.real(mode)? } else { 0.0 };
                    m.points[k - 1] = Vec3::new(x, y, z);
                }
                s.close_body(mode)?;
                s.expect(b')')?;
            }
            (12, _) => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                if v.len() < 3 {
                    return fail("a cell section header has fewer than 3 numbers");
                }
                let (zone, first, last) = (v[0], v[1], v[2]);
                if zone == 0 {
                    m.cells = last;
                } else {
                    if first == 0 || last < first {
                        return fail(format!("cell zone {zone} declares cells {first} to {last}"));
                    }
                    m.cells = m.cells.max(last);
                    m.cell_zones.push(CellZone {
                        id: zone,
                        name: None,
                        cells: first - 1..last,
                    });
                }
                if s.peek() == Some(b'(') {
                    if mode == Mode::Text {
                        s.i += 1;
                        s.skip_balanced()?;
                    } else {
                        // the cell types of a mixed zone: one integer each
                        declared(last.saturating_sub(first) + 1, 4, mode, left, "cell types")?;
                        s.open_body()?;
                        for _ in first..=last {
                            s.int(mode)?;
                        }
                        s.close_body(mode)?;
                    }
                }
                s.expect(b')')?;
            }
            (13, _) => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                if v.len() < 4 {
                    return fail("a face section header has fewer than 4 numbers");
                }
                let (zone, first, last) = (v[0], v[1], v[2]);
                if zone == 0 {
                    if s.peek() == Some(b'(') {
                        s.i += 1;
                        s.skip_balanced()?;
                    }
                    s.expect(b')')?;
                    continue;
                }
                if first == 0 || last < first {
                    return fail(format!("face zone {zone} declares faces {first} to {last}"));
                }
                let (bc, kind) = (v[3], v.get(4).copied().unwrap_or(0));
                declared((last - first + 1) * 4, 4, mode, left, "faces")?;
                let start = m.c0.len();
                s.open_body()?;
                for _ in first..=last {
                    let n = match kind {
                        0 | 5 => s.int(mode)?,
                        2 => 2,
                        3 => 3,
                        4 => 4,
                        k => return fail(format!("face zone {zone} has the face type {k}")),
                    };
                    if !(2..=1024).contains(&n) {
                        return fail(format!("face zone {zone} has a face of {n} nodes"));
                    }
                    for _ in 0..n {
                        let node = s.int(mode)?;
                        if node == 0 || node > declared_points.max(m.points.len()) {
                            return fail(format!("face zone {zone} names the node {node}"));
                        }
                        m.face_nodes.push(node - 1);
                    }
                    m.face_offsets.push(m.face_nodes.len());
                    let c0 = s.int(mode)?;
                    let c1 = s.int(mode)?;
                    let (c0, c1) = match (c0, c1) {
                        (0, 0) => return fail(format!("a face of zone {zone} has no cell")),
                        // only c1 given: that cell becomes c0 and the ring
                        // is turned, so the winding rule stays the same
                        (0, c) => {
                            let at = m.face_offsets[m.face_offsets.len() - 2];
                            m.face_nodes[at..].reverse();
                            (c, 0)
                        }
                        (c, d) => (c, d),
                    };
                    m.c0.push(c0 - 1);
                    m.c1.push(if c1 == 0 { None } else { Some(c1 - 1) });
                }
                s.close_body(mode)?;
                s.expect(b')')?;
                face_index.push((first, last, start));
                m.face_zones.push(FaceZone {
                    id: zone,
                    bc,
                    name: None,
                    kind: None,
                    faces: start..m.c0.len(),
                });
            }
            (18, _) => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                if v.len() < 2 || v[1] < v[0] {
                    return fail("a periodic section header is not first and last");
                }
                let (first, last) = (v[0], v[1]);
                declared((last - first + 1) * 2, 4, mode, left, "periodic faces")?;
                s.open_body()?;
                for _ in first..=last {
                    let a = s.int(mode)?;
                    let b = s.int(mode)?;
                    periodic_raw.push((a, b));
                }
                s.close_body(mode)?;
                s.expect(b')')?;
            }
            (39 | 45, false) => {
                let h = s.header()?;
                if h.len() >= 3 {
                    let id = std::str::from_utf8(h[0])
                        .ok()
                        .and_then(|t| t.parse().ok())
                        .ok_or_else(|| FluentError(format!("zone section {index} has no id")))?;
                    names.push((
                        id,
                        String::from_utf8_lossy(h[1]).into_owned(),
                        String::from_utf8_lossy(h[2]).into_owned(),
                    ));
                }
                s.skip_balanced()?;
            }
            (_, true) => {
                // another binary section: skip its header and data
                if s.peek() == Some(b'(') {
                    s.i += 1;
                    s.skip_balanced()?;
                }
                if s.peek() == Some(b'(') {
                    s.i += 1;
                    s.close_body(mode)?;
                }
                s.expect(b')')?;
            }
            _ => s.skip_balanced()?,
        }
    }
    if m.cells == 0 || m.c0.is_empty() {
        return fail("the file has no cells or no faces");
    }
    for (id, kind, name) in names {
        for z in m.face_zones.iter_mut().filter(|z| z.id == id) {
            z.name = Some(name.clone());
            z.kind = Some(kind.clone());
        }
        for z in m.cell_zones.iter_mut().filter(|z| z.id == id) {
            z.name = Some(name.clone());
        }
    }
    // faces with only c1 in the file were stored with that cell as c0;
    // their ring winding is kept: cells are turned outward as a whole
    let file_face = |f: usize| -> Option<usize> {
        face_index
            .iter()
            .find(|(a, b, _)| (*a..=*b).contains(&f))
            .map(|(a, _, st)| st + f - a)
    };
    for (a, b) in periodic_raw {
        match (file_face(a), file_face(b)) {
            (Some(x), Some(y)) => m.periodic.push((x, y)),
            _ => return fail(format!("periodic pair {a} {b} names a missing face")),
        }
    }
    for (f, &c) in m.c0.iter().enumerate() {
        if c >= m.cells || m.c1[f].is_some_and(|d| d >= m.cells) {
            return fail(format!("face {} names a cell past {}", f + 1, m.cells));
        }
    }
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep rule (SW-18). Invariant: `FaceLists::edit` grows interior rings
    /// in place (the other rings keep their nodes and cells), adds the new
    /// interior faces and drops the boundary faces it is told to, with the
    /// patches renumbered. Breaks if a grown ring shifts the ones after it
    /// by a wrong offset; the connect tests would show only a wrong cell
    /// somewhere, this names the ring.
    #[test]
    fn face_lists_grow_rings_in_place_and_drop_boundary_faces() {
        let mut l = FaceLists::default();
        l.interior(&[0, 1, 2], 0, 1);
        l.interior(&[3, 4, 5, 6], 1, 2);
        l.interior(&[7, 8, 9], 2, 3);
        l.interior(&[10, 11, 12], 3, 4);
        l.boundary(&[1, 2, 3], 0, 0);
        l.boundary(&[4, 5, 6], 1, 1);
        let mut e = FaceEdits::default();
        e.interior.insert(0, vec![0, 20, 1, 2]);
        e.interior.insert(2, vec![7, 21, 22, 8, 9]);
        e.boundary.insert(0, vec![1, 2, 23, 3]);
        e.drop_boundary.insert(1);
        e.add_interior.push((vec![30, 31, 32], 4, 0));
        l.edit(e, &[1, 0]);
        let rings: Vec<&[usize]> = (0..l.interior_count())
            .map(|k| l.interior_ring(k))
            .collect();
        assert_eq!(
            rings,
            [
                &[0, 20, 1, 2][..],
                &[3, 4, 5, 6],
                &[7, 21, 22, 8, 9],
                &[10, 11, 12],
                &[30, 31, 32]
            ]
        );
        assert_eq!(l.boundary_count(), 1);
        assert_eq!(l.boundary_face(0), (&[1, 2, 23, 3][..], 0, 1));
    }

    /// Two hexahedra side by side, one interior face, walls named by a 45
    /// section, an unnamed velocity inlet.
    const TWO_HEXES: &str = r#"(0 "made up")
(2 3)
(10 (0 1 c 0 3))
(10 (1 1 c 1 3)(
0 0 0
1 0 0
2 0 0
0 1 0
1 1 0
2 1 0
0 0 1
1 0 1
2 0 1
0 1 1
1 1 1
2 1 1
))
(12 (0 1 2 0))
(12 (2 1 2 1 4))
(13 (0 1 b 0))
(13 (3 1 1 2 4)(
2 5 b 8 1 2
))
(13 (4 2 2 a 4)(
7 a 4 1 1 0
))
(13 (5 3 b 3 4)(
6 c 9 3 2 0
4 5 2 1 1 0
5 6 3 2 2 0
8 b a 7 1 0
9 c b 8 2 0
2 8 7 1 1 0
3 9 8 2 2 0
a b 5 4 1 0
b c 6 5 2 0
))
(45 (5 wall sides)())
"#;

    #[test]
    fn reads_two_hexes_and_hands_them_off() {
        let mut m = read_fluent(TWO_HEXES.as_bytes()).unwrap();
        assert!(!m.orient());
        assert_eq!((m.points.len(), m.cells, m.face_count()), (12, 2, 11));
        assert_eq!(m.face_zones.len(), 3);
        assert_eq!(m.face_zone_name(1), "zone4");
        assert_eq!(m.face_zone_name(2), "sides");
        let h = m.to_handoff().unwrap();
        let s = h.summary();
        assert_eq!((s.cells, s.interior_faces, s.boundary_faces), (2, 1, 10));
        assert!((s.total_volume - 2.0).abs() < 1e-12);
        assert_eq!(h.zones, ["fluid"]);
        assert_eq!(h.patches[0].role, PatchRole::Inlet);
        assert_eq!(h.patches[1].role, PatchRole::Wall);
    }

    /// The two hexahedra again, nodes and faces as double-precision
    /// binary sections.
    fn two_hexes_binary(cut: usize) -> Vec<u8> {
        let text = read_fluent(TWO_HEXES.as_bytes()).unwrap();
        let mut b: Vec<u8> = b"(2 3)\n(10 (0 1 c 0 3))\n(3010 (1 1 c 1 3)(".to_vec();
        for p in &text.points {
            for x in [p.x, p.y, p.z] {
                b.extend_from_slice(&x.to_le_bytes());
            }
        }
        b.extend_from_slice(
            b"\nEnd of Binary Section 3010)\n)\n(12 (0 1 2 0))\n(12 (2 1 2 1 4))\n",
        );
        let mut first = 1;
        for (z, zone) in text.face_zones.iter().enumerate() {
            let last = first + zone.faces.len() - 1;
            b.extend_from_slice(
                format!("(3013 ({:x} {first:x} {last:x} {:x} 0)(", zone.id, zone.bc).as_bytes(),
            );
            for f in zone.faces.clone() {
                let ring = text.face(f);
                let mut put = |v: usize| b.extend_from_slice(&(v as i32).to_le_bytes());
                put(ring.len());
                for &n in ring {
                    put(n + 1);
                }
                put(text.c0[f] + 1);
                put(text.c1[f].map_or(0, |c| c + 1));
            }
            b.extend_from_slice(b"\nEnd of Binary Section 3013)\n)\n");
            first = last + 1;
            let _ = z;
        }
        b.extend_from_slice(b"(45 (5 wall sides)())\n");
        b.truncate(b.len() - cut);
        b
    }

    #[test]
    fn reads_binary_sections_as_their_text_forms() {
        let text = read_fluent(TWO_HEXES.as_bytes()).unwrap();
        let bin = read_fluent(&two_hexes_binary(0)).unwrap();
        assert_eq!(bin.points, text.points);
        assert_eq!(
            (bin.cells, bin.face_count()),
            (text.cells, text.face_count())
        );
        for f in 0..text.face_count() {
            assert_eq!(bin.face(f), text.face(f));
        }
        assert_eq!(bin.face_zone_name(2), "sides");
        // a file cut inside a binary section is refused, not read short
        let e = read_fluent(&two_hexes_binary(150)).unwrap_err();
        assert!(e.0.contains("binary") || e.0.contains("declared"), "{e}");
    }
}
