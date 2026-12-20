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
//! Binary sections (2010, 3010, ...) are refused. Every other section is
//! skipped.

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

    /// The zone name, or one made of the id and the boundary type.
    pub fn face_zone_name(&self, z: usize) -> String {
        let zone = &self.face_zones[z];
        zone.name
            .clone()
            .unwrap_or_else(|| format!("zone_{}_{}", zone.id, zone.bc_name()))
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
                role: role_of(&source, zone.bc),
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
        let zones = self
            .cell_zones
            .iter()
            .map(|z| handoff_name(&z.name.clone().unwrap_or_else(|| format!("zone_{}", z.id))))
            .collect();
        Ok(b.finish(self.points.clone(), zone_of_cell, zones, patches)?)
    }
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

/// The role of a zone: from its name when the name says one, else from
/// Fluent's boundary type.
pub fn role_of(name: &str, bc: usize) -> PatchRole {
    match PatchRole::from_name(name) {
        PatchRole::Unspecified | PatchRole::Interface => role_of_bc(bc),
        r => r,
    }
}

fn role_of_bc(bc: usize) -> PatchRole {
    match bc {
        3 => PatchRole::Wall,
        4 | 10 | 20 => PatchRole::Inlet,
        5 | 36 => PatchRole::Outlet,
        7 | 37 => PatchRole::Symmetry,
        _ => PatchRole::Unspecified,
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
    let mut names: Vec<(usize, String)> = Vec::new();
    // faces are stored in file order; their file indices map through this
    let mut face_index: Vec<(usize, usize, usize)> = Vec::new(); // (first, last, start)
    let mut periodic_raw: Vec<(usize, usize)> = Vec::new();
    let mut declared_points = 0;
    while let Some(c) = s.peek() {
        if c != b'(' {
            return fail(format!("expected a section at byte {}", s.i));
        }
        s.i += 1;
        let index = s.dec()?;
        match index {
            2 => {
                dims = s.dec()?;
                s.expect(b')')?;
            }
            10 => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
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
                    s.expect(b')')?;
                    continue;
                }
                let nd = v.get(4).copied().unwrap_or(dims);
                if first == 0 || last < first || last > bytes.len() / 6 {
                    return fail(format!("node zone {zone} declares nodes {first} to {last}"));
                }
                if m.points.len() < last {
                    m.points.resize(last, Vec3::ZERO);
                }
                s.expect(b'(')?;
                for k in first..=last {
                    let x = s.float()?;
                    let y = s.float()?;
                    let z = if nd == 3 { s.float()? } else { 0.0 };
                    m.points[k - 1] = Vec3::new(x, y, z);
                }
                s.expect(b')')?;
                s.expect(b')')?;
            }
            12 => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                let (zone, first, last) = (v[0], v[1], v[2]);
                if zone == 0 {
                    m.cells = last;
                } else {
                    m.cells = m.cells.max(last);
                    m.cell_zones.push(CellZone {
                        id: zone,
                        name: None,
                        cells: first - 1..last,
                    });
                }
                if s.peek() == Some(b'(') {
                    s.i += 1;
                    s.skip_balanced()?;
                }
                s.expect(b')')?;
            }
            13 => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                let (zone, first, last) = (v[0], v[1], v[2]);
                if zone == 0 {
                    s.expect(b')')?;
                    continue;
                }
                let (bc, kind) = (v[3], v.get(4).copied().unwrap_or(0));
                let start = m.c0.len();
                s.expect(b'(')?;
                for _ in first..=last {
                    let n = match kind {
                        0 | 5 => s.hex()?,
                        2 => 2,
                        3 => 3,
                        4 => 4,
                        k => return fail(format!("face zone {zone} has the face type {k}")),
                    };
                    for _ in 0..n {
                        let node = s.hex()?;
                        if node == 0 || node > declared_points.max(m.points.len()) {
                            return fail(format!("face zone {zone} names the node {node}"));
                        }
                        m.face_nodes.push(node - 1);
                    }
                    m.face_offsets.push(m.face_nodes.len());
                    let c0 = s.hex()?;
                    let c1 = s.hex()?;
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
                s.expect(b')')?;
                s.expect(b')')?;
                face_index.push((first, last, start));
                m.face_zones.push(FaceZone {
                    id: zone,
                    bc,
                    name: None,
                    faces: start..m.c0.len(),
                });
            }
            18 => {
                let h = s.header()?;
                let v: Vec<usize> = h.iter().map(|w| hex_of(w)).collect::<Result<_, _>>()?;
                let (first, last) = (v[0], v[1]);
                s.expect(b'(')?;
                for _ in first..=last {
                    let a = s.hex()?;
                    let b = s.hex()?;
                    periodic_raw.push((a, b));
                }
                s.expect(b')')?;
                s.expect(b')')?;
            }
            39 | 45 => {
                let h = s.header()?;
                if h.len() >= 3 {
                    let id = std::str::from_utf8(h[0])
                        .ok()
                        .and_then(|t| t.parse().ok())
                        .ok_or_else(|| FluentError(format!("zone section {index} has no id")))?;
                    names.push((id, String::from_utf8_lossy(h[2]).into_owned()));
                }
                s.skip_balanced()?;
            }
            i if i >= 2000 => {
                return fail(format!(
                    "binary section {i}: only ASCII Fluent files are read"
                ));
            }
            _ => s.skip_balanced()?,
        }
    }
    if m.cells == 0 || m.c0.is_empty() {
        return fail("the file has no cells or no faces");
    }
    for (id, name) in names {
        for z in m.face_zones.iter_mut().filter(|z| z.id == id) {
            z.name = Some(name.clone());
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
        assert_eq!(m.face_zone_name(1), "zone_4_velocity-inlet");
        assert_eq!(m.face_zone_name(2), "sides");
        let h = m.to_handoff().unwrap();
        let s = h.summary();
        assert_eq!((s.cells, s.interior_faces, s.boundary_faces), (2, 1, 10));
        assert!((s.total_volume - 2.0).abs() < 1e-12);
        assert_eq!(h.patches[0].role, PatchRole::Inlet);
        assert_eq!(h.patches[1].role, PatchRole::Wall);
    }

    #[test]
    fn refuses_binary_sections() {
        let e = read_fluent(b"(2 3)\n(2010 (1 1 2 1 3)(\x00\x00))").unwrap_err();
        assert!(e.0.contains("binary"), "{e}");
    }
}
