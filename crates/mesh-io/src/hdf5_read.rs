//! A small HDF5 reader for the files MurmelCraft and KoflCraft write: the
//! surface file of MurmelCraft's patch editor above all.
//!
//! Written from the HDF5 File Format Specification version 3.0 (The HDF
//! Group), as the writer ([`crate::hdf5`]) is: superblock versions 2 and 3
//! (section II.A), version 2 object headers with continuation blocks
//! (IV.A.1.b, IV.A.2.q), links stored in the header (Link message
//! IV.A.2.g), attributes stored in the header (Attribute message versions
//! 1 to 3, IV.A.2.m), the Dataspace (IV.A.2.b), Datatype (IV.A.2.d) and
//! Data Layout (IV.A.2.i, versions 3 and 4: compact and contiguous)
//! messages, fixed-point, floating-point and string elements, and
//! variable-length strings in global heap collections (III.E). Checksums
//! (Jenkins lookup3) of the superblock and object headers are verified.
//!
//! Anything else (old-style groups, dense link or attribute storage,
//! chunked or filtered data, big-endian data) is refused with a message
//! that names it: such a file was not written by MurmelCraft.
//!
//! The file is held in memory as bytes. Every address and length is
//! checked against the file before it is read, so a broken file gives an
//! error, never a panic or an allocation larger than the file.

use std::collections::BTreeMap;
use std::fmt;

use crate::hdf5::lookup3;

const SIGNATURE: &[u8; 8] = b"\x89HDF\r\n\x1a\n";
const UNDEFINED: u64 = u64::MAX;

/// Why a file cannot be read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct H5Error(pub String);

impl fmt::Display for H5Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for H5Error {}

fn bad<T>(message: impl Into<String>) -> Result<T, H5Error> {
    Err(H5Error(message.into()))
}

/// A bounds-checked cursor over the file's bytes.
#[derive(Clone, Copy)]
struct Cursor<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn at(data: &'a [u8], pos: u64) -> Result<Self, H5Error> {
        match usize::try_from(pos) {
            Ok(p) if p <= data.len() => Ok(Self { data, pos: p }),
            _ => bad(format!("an address ({pos}) lies past the end of the file")),
        }
    }

    fn take(&mut self, n: usize) -> Result<&'a [u8], H5Error> {
        let end = self
            .pos
            .checked_add(n)
            .filter(|&e| e <= self.data.len())
            .ok_or_else(|| H5Error("the file ends inside a structure".into()))?;
        let s = &self.data[self.pos..end];
        self.pos = end;
        Ok(s)
    }

    fn u8(&mut self) -> Result<u8, H5Error> {
        Ok(self.take(1)?[0])
    }

    fn u16(&mut self) -> Result<u16, H5Error> {
        let b = self.take(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    fn u32(&mut self) -> Result<u32, H5Error> {
        let b = self.take(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    /// An unsigned little-endian number of `n` bytes (1 to 8).
    fn uint(&mut self, n: usize) -> Result<u64, H5Error> {
        if !(1..=8).contains(&n) {
            return bad(format!("a field of {n} bytes"));
        }
        let b = self.take(n)?;
        let mut v = [0u8; 8];
        v[..n].copy_from_slice(b);
        Ok(u64::from_le_bytes(v))
    }
}

/// The element type of a dataset or attribute.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ElementType {
    /// Little-endian integer of this many bytes.
    Int { size: usize, signed: bool },
    /// Little-endian IEEE float of 4 or 8 bytes.
    Float { size: usize },
    /// A fixed-length string of this many bytes (NUL padded or terminated).
    FixedString(usize),
    /// A variable-length string (global heap).
    VarString,
}

impl ElementType {
    fn size(self, offsets: usize) -> usize {
        match self {
            Self::Int { size, .. } | Self::Float { size } | Self::FixedString(size) => size,
            // length (4), collection address, object index (4)
            Self::VarString => 8 + offsets,
        }
    }
}

/// A dataset or an attribute value: its type, shape and raw bytes.
#[derive(Clone, Debug)]
pub struct Value {
    pub element: ElementType,
    /// Empty for a scalar.
    pub shape: Vec<u64>,
    bytes: Vec<u8>,
}

/// An object of the file: a group (links and attributes) or a dataset.
#[derive(Clone, Debug, Default)]
pub struct Object {
    pub links: BTreeMap<String, Link>,
    pub attributes: BTreeMap<String, Value>,
    dataset: Option<DatasetInfo>,
}

#[derive(Clone, Debug)]
pub enum Link {
    Hard(u64),
    Soft(String),
}

#[derive(Clone, Debug)]
struct DatasetInfo {
    element: ElementType,
    shape: Vec<u64>,
    /// Compact data, or the address and size of contiguous data.
    data: Layout,
}

#[derive(Clone, Debug)]
enum Layout {
    Compact(Vec<u8>),
    Contiguous { address: u64, size: u64 },
}

/// An open HDF5 file.
pub struct H5<'a> {
    data: &'a [u8],
    offsets: usize,
    lengths: usize,
    root: u64,
    objects: std::cell::RefCell<BTreeMap<u64, Object>>,
}

impl<'a> H5<'a> {
    /// Read the superblock of `data`.
    pub fn new(data: &'a [u8]) -> Result<Self, H5Error> {
        if data.len() < 12 || &data[..8] != SIGNATURE {
            return bad("not an HDF5 file (no HDF5 signature at its start)");
        }
        let version = data[8];
        if !(2..=3).contains(&version) {
            return bad(format!(
                "HDF5 superblock version {version}; this reader takes versions 2 and 3, as MurmelCraft writes"
            ));
        }
        let mut c = Cursor::at(data, 9)?;
        let offsets = c.u8()? as usize;
        let lengths = c.u8()? as usize;
        if !matches!(offsets, 2 | 4 | 8) || !matches!(lengths, 2 | 4 | 8) {
            return bad("HDF5 offset or length sizes other than 2, 4 or 8 bytes");
        }
        let _flags = c.u8()?;
        let base = c.uint(offsets)?;
        let _extension = c.uint(offsets)?;
        let eof = c.uint(offsets)?;
        let root = c.uint(offsets)?;
        let end = c.pos;
        let sum = c.u32()?;
        if lookup3(&data[..end]) != sum {
            return bad("the HDF5 superblock checksum does not match: the file is damaged");
        }
        if base != 0 {
            return bad("an HDF5 base address other than 0");
        }
        if eof > data.len() as u64 {
            return bad(format!(
                "the file is truncated: its HDF5 superblock says {eof} bytes, the file has {}",
                data.len()
            ));
        }
        Ok(Self {
            data,
            offsets,
            lengths,
            root,
            objects: Default::default(),
        })
    }

    /// The object at a path of hard or soft links from the root, such as
    /// `/VTKHDF/Points`.
    pub fn object(&self, path: &str) -> Result<Object, H5Error> {
        let mut addr = self.root;
        let mut hops = 0;
        let mut parts: Vec<String> = path
            .split('/')
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .collect();
        parts.reverse();
        while let Some(name) = parts.pop() {
            let obj = self.header(addr)?;
            match obj.links.get(&name) {
                Some(Link::Hard(a)) => addr = *a,
                Some(Link::Soft(target)) => {
                    hops += 1;
                    if hops > 16 {
                        return bad(format!("soft links loop at {path}"));
                    }
                    if !target.starts_with('/') {
                        return bad(format!("relative soft link {target:?}"));
                    }
                    addr = self.root;
                    let mut more: Vec<String> = target
                        .split('/')
                        .filter(|s| !s.is_empty())
                        .map(str::to_string)
                        .collect();
                    more.reverse();
                    parts.extend(more);
                }
                None => return bad(format!("{path}: no {name:?} in the file")),
            }
        }
        self.header(addr)
    }

    /// Whether `path` exists.
    pub fn has(&self, path: &str) -> bool {
        self.object(path).is_ok()
    }

    /// The dataset at `path`, with its data.
    pub fn dataset(&self, path: &str) -> Result<Value, H5Error> {
        let obj = self.object(path)?;
        let info = obj
            .dataset
            .ok_or_else(|| H5Error(format!("{path} is a group, not a dataset")))?;
        let count = count_of(&info.shape)?;
        let size = (info.element.size(self.offsets) as u64)
            .checked_mul(count)
            .ok_or_else(|| H5Error(format!("{path}: its size overflows")))?;
        let bytes = match info.data {
            Layout::Compact(b) => {
                if (b.len() as u64) < size {
                    return bad(format!("{path}: compact data shorter than its shape"));
                }
                b
            }
            Layout::Contiguous { address, size: s } => {
                if size == 0 {
                    Vec::new()
                } else {
                    if s < size || address == UNDEFINED {
                        return bad(format!("{path}: its data is shorter than its shape"));
                    }
                    let n =
                        usize::try_from(size).map_err(|_| H5Error(format!("{path} too large")))?;
                    Cursor::at(self.data, address)?.take(n)?.to_vec()
                }
            }
        };
        Ok(Value {
            element: info.element,
            shape: info.shape,
            bytes,
        })
    }

    /// Integers of a dataset or attribute, any integer width, widened.
    pub fn ints(&self, v: &Value) -> Result<Vec<i64>, H5Error> {
        let ElementType::Int { size, signed } = v.element else {
            return bad("expected integers");
        };
        let n = count_of(&v.shape)? as usize;
        let mut out = Vec::with_capacity(n.min(v.bytes.len() / size.max(1)));
        for chunk in v.bytes.chunks_exact(size).take(n) {
            let mut b = [0u8; 8];
            b[..size].copy_from_slice(chunk);
            let raw = u64::from_le_bytes(b);
            let value = if signed && size < 8 {
                let shift = 64 - 8 * size as u32;
                ((raw << shift) as i64) >> shift
            } else {
                raw as i64
            };
            if !signed && size == 8 && value < 0 {
                return bad("an unsigned 64-bit integer too large");
            }
            out.push(value);
        }
        Ok(out)
    }

    /// Floats of a dataset or attribute (4 or 8 bytes), as `f64`.
    pub fn floats(&self, v: &Value) -> Result<Vec<f64>, H5Error> {
        let ElementType::Float { size } = v.element else {
            return bad("expected floating-point numbers");
        };
        let n = count_of(&v.shape)? as usize;
        Ok(match size {
            8 => v
                .bytes
                .as_chunks::<8>()
                .0
                .iter()
                .take(n)
                .map(|c| f64::from_le_bytes(*c))
                .collect(),
            _ => v
                .bytes
                .as_chunks::<4>()
                .0
                .iter()
                .take(n)
                .map(|c| f64::from(f32::from_le_bytes(*c)))
                .collect(),
        })
    }

    /// Strings of a dataset or attribute: fixed-length (padding removed)
    /// or variable-length (read from the global heap). Must be UTF-8.
    pub fn strings(&self, v: &Value) -> Result<Vec<String>, H5Error> {
        let n = count_of(&v.shape)? as usize;
        let utf8 = |b: &[u8]| {
            String::from_utf8(b.to_vec()).map_err(|_| H5Error("a string is not UTF-8".into()))
        };
        match v.element {
            ElementType::FixedString(size) => v
                .bytes
                .chunks_exact(size.max(1))
                .take(n)
                .map(|c| {
                    let end = c.iter().position(|&b| b == 0).unwrap_or(c.len());
                    let s = &c[..end];
                    utf8(s.trim_ascii_end())
                })
                .collect(),
            ElementType::VarString => {
                let width = 8 + self.offsets;
                let mut out = Vec::with_capacity(n.min(v.bytes.len() / width));
                let mut heaps: BTreeMap<u64, BTreeMap<u16, (usize, usize)>> = BTreeMap::new();
                for chunk in v.bytes.chunks_exact(width).take(n) {
                    let mut c = Cursor {
                        data: chunk,
                        pos: 0,
                    };
                    let length = c.u32()? as usize;
                    let collection = c.uint(self.offsets)?;
                    let index = c.u32()?;
                    if length == 0 && (collection == 0 || collection == UNDEFINED) {
                        out.push(String::new());
                        continue;
                    }
                    if let std::collections::btree_map::Entry::Vacant(e) = heaps.entry(collection) {
                        e.insert(self.global_heap(collection)?);
                    }
                    let index = u16::try_from(index)
                        .map_err(|_| H5Error("a global heap index out of range".into()))?;
                    let &(start, size) = heaps[&collection]
                        .get(&index)
                        .ok_or_else(|| H5Error(format!("global heap object {index} is missing")))?;
                    if length > size {
                        return bad("a variable-length string is longer than its heap object");
                    }
                    let bytes = &self.data[start..start + length];
                    let end = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
                    out.push(utf8(&bytes[..end])?);
                }
                Ok(out)
            }
            _ => bad("expected strings"),
        }
    }

    /// The objects of the global heap collection at `addr`: index to
    /// (start in the file, size).
    fn global_heap(&self, addr: u64) -> Result<BTreeMap<u16, (usize, usize)>, H5Error> {
        let mut c = Cursor::at(self.data, addr)?;
        if c.take(4)? != b"GCOL" {
            return bad("a variable-length string points to no global heap collection");
        }
        let version = c.u8()?;
        if version != 1 {
            return bad(format!("global heap version {version}"));
        }
        c.take(3)?;
        let size = c.uint(self.lengths)?;
        let start = c.pos;
        let end = usize::try_from(addr)
            .ok()
            .and_then(|a| a.checked_add(usize::try_from(size).ok()?))
            .filter(|&e| e <= self.data.len() && e >= start)
            .ok_or_else(|| H5Error("a global heap collection past the end of the file".into()))?;
        let mut objects = BTreeMap::new();
        // each object: index (2), references (2), reserved (4), size, data padded to 8
        while c.pos + 8 + self.lengths <= end {
            let index = c.u16()?;
            if index == 0 {
                break; // free space to the end of the collection
            }
            c.u16()?;
            c.take(4)?;
            let n = usize::try_from(c.uint(self.lengths)?)
                .map_err(|_| H5Error("a global heap object too large".into()))?;
            let data_start = c.pos;
            let padded = n.div_ceil(8) * 8;
            if data_start + padded > end {
                return bad("a global heap object runs past its collection");
            }
            c.take(padded)?;
            objects.insert(index, (data_start, n));
        }
        Ok(objects)
    }

    /// Parse (and cache) the object header at `addr`.
    fn header(&self, addr: u64) -> Result<Object, H5Error> {
        if let Some(o) = self.objects.borrow().get(&addr) {
            return Ok(o.clone());
        }
        if self.objects.borrow().len() > 100_000 {
            return bad("more than 100,000 objects");
        }
        let obj = self.parse_header(addr)?;
        self.objects.borrow_mut().insert(addr, obj.clone());
        Ok(obj)
    }

    fn parse_header(&self, addr: u64) -> Result<Object, H5Error> {
        let mut c = Cursor::at(self.data, addr)?;
        if c.take(4)? != b"OHDR" {
            return bad(format!(
                "no version 2 object header at address {addr} (an older HDF5 layout that MurmelCraft does not write)"
            ));
        }
        let version = c.u8()?;
        if version != 2 {
            return bad(format!("object header version {version}"));
        }
        let flags = c.u8()?;
        if flags & 0x20 != 0 {
            c.take(16)?; // access, modification, change, birth times
        }
        if flags & 0x10 != 0 {
            c.take(4)?; // attribute storage phase change values
        }
        let chunk_size = c.uint(1 << (flags & 3))? as usize;
        let order = flags & 0x04 != 0;
        let start = c.pos;
        let body = c.take(chunk_size)?;
        let sum = Cursor {
            data: self.data,
            pos: start + chunk_size,
        }
        .u32()?;
        let head = usize::try_from(addr).map_err(|_| H5Error("address".into()))?;
        if lookup3(&self.data[head..start + chunk_size]) != sum {
            return bad(format!(
                "the object header checksum at address {addr} does not match: the file is damaged"
            ));
        }
        let mut messages: Vec<(u8, Vec<u8>)> = Vec::new();
        let mut blocks = vec![body.to_vec()];
        let mut seen = 0;
        while let Some(block) = blocks.pop() {
            seen += 1;
            if seen > 1_000 {
                return bad("too many object header continuation blocks");
            }
            let mut m = Cursor {
                data: &block,
                pos: 0,
            };
            let prefix = 4 + if order { 2 } else { 0 };
            while m.pos + prefix <= block.len() {
                let kind = m.u8()?;
                let size = m.u16()? as usize;
                let _mflags = m.u8()?;
                if order {
                    m.u16()?;
                }
                let payload = m.take(size)?.to_vec();
                if kind == 0x10 {
                    // continuation: address and length of an OCHK block
                    let mut p = Cursor {
                        data: &payload,
                        pos: 0,
                    };
                    let at = p.uint(self.offsets)?;
                    let len = p.uint(self.lengths)? as usize;
                    let mut b = Cursor::at(self.data, at)?;
                    let whole = b.take(len)?;
                    if len < 8 || &whole[..4] != b"OCHK" {
                        return bad("a broken object header continuation block");
                    }
                    let check = u32::from_le_bytes(whole[len - 4..].try_into().unwrap_or([0; 4]));
                    if lookup3(&whole[..len - 4]) != check {
                        return bad("an object header continuation checksum does not match");
                    }
                    blocks.push(whole[4..len - 4].to_vec());
                } else {
                    messages.push((kind, payload));
                }
            }
        }
        let mut obj = Object::default();
        let (mut space, mut element, mut layout) = (None, None, None);
        for (kind, payload) in messages {
            let mut p = Cursor {
                data: &payload,
                pos: 0,
            };
            match kind {
                0x01 => space = Some(self.dataspace(&mut p)?),
                0x03 => element = Some(self.datatype(&mut p)?),
                0x08 => layout = Some(self.layout(&mut p)?),
                0x06 => {
                    let (name, link) = self.link(&mut p)?;
                    obj.links.insert(name, link);
                }
                0x0C => {
                    let (name, value) = self.attribute(&mut p)?;
                    obj.attributes.insert(name, value);
                }
                0x02 => {
                    // link info: dense storage when the fractal heap is defined
                    let _v = p.u8()?;
                    let f = p.u8()?;
                    if f & 1 != 0 {
                        p.take(8)?;
                    }
                    let heap = p.uint(self.offsets)?;
                    if heap != UNDEFINED {
                        return bad("links in dense storage (more links than MurmelCraft writes)");
                    }
                }
                0x15 => {
                    let _v = p.u8()?;
                    let f = p.u8()?;
                    if f & 1 != 0 {
                        p.take(2)?;
                    }
                    let heap = p.uint(self.offsets)?;
                    if heap != UNDEFINED {
                        return bad("attributes in dense storage");
                    }
                }
                0x11 => return bad("an old-style group (symbol table): not a MurmelCraft file"),
                0x0B => return bad("compressed (filtered) data: not a MurmelCraft file"),
                _ => {}
            }
        }
        if let (Some(shape), Some(element), Some(data)) = (space, element, layout) {
            obj.dataset = Some(DatasetInfo {
                element,
                shape,
                data,
            });
        }
        Ok(obj)
    }

    fn dataspace(&self, p: &mut Cursor<'_>) -> Result<Vec<u64>, H5Error> {
        let version = p.u8()?;
        let rank = p.u8()? as usize;
        let flags = p.u8()?;
        match version {
            1 => {
                p.take(5)?;
            }
            2 => {
                let kind = p.u8()?;
                if kind == 2 {
                    return Ok(vec![0]); // null dataspace: no elements
                }
            }
            v => return bad(format!("dataspace version {v}")),
        }
        if rank > 32 {
            return bad("a dataspace of more than 32 dimensions");
        }
        let mut dims = Vec::with_capacity(rank);
        for _ in 0..rank {
            dims.push(p.uint(self.lengths)?);
        }
        if flags & 1 != 0 {
            for _ in 0..rank {
                p.uint(self.lengths)?;
            }
        }
        Ok(dims)
    }

    fn datatype(&self, p: &mut Cursor<'_>) -> Result<ElementType, H5Error> {
        let head = p.u8()?;
        let class = head & 0x0f;
        let bits = [p.u8()?, p.u8()?, p.u8()?];
        let size = p.u32()? as usize;
        match class {
            0 => {
                if bits[0] & 1 != 0 {
                    return bad("big-endian integers");
                }
                if !matches!(size, 1 | 2 | 4 | 8) {
                    return bad(format!("an integer of {size} bytes"));
                }
                p.take(4)?;
                Ok(ElementType::Int {
                    size,
                    signed: bits[0] & 0x08 != 0,
                })
            }
            1 => {
                if bits[0] & 1 != 0 || bits[0] & 0x40 != 0 {
                    return bad("big-endian floating-point numbers");
                }
                if !matches!(size, 4 | 8) {
                    return bad(format!("a float of {size} bytes"));
                }
                p.take(12)?;
                Ok(ElementType::Float { size })
            }
            3 => Ok(ElementType::FixedString(size)),
            9 => {
                // bits 0-3: 0 sequence, 1 string
                if bits[0] & 0x0f != 1 {
                    return bad("a variable-length sequence that is not a string");
                }
                let _base = self.datatype(p);
                Ok(ElementType::VarString)
            }
            c => bad(format!("HDF5 datatype class {c}")),
        }
    }

    fn layout(&self, p: &mut Cursor<'_>) -> Result<Layout, H5Error> {
        let version = p.u8()?;
        if !(3..=4).contains(&version) {
            return bad(format!("data layout version {version}"));
        }
        match p.u8()? {
            0 => {
                let n = p.u16()? as usize;
                Ok(Layout::Compact(p.take(n)?.to_vec()))
            }
            1 => Ok(Layout::Contiguous {
                address: p.uint(self.offsets)?,
                size: p.uint(self.lengths)?,
            }),
            2 => bad(
                "chunked data: not a MurmelCraft file (save the surface again from MurmelCraft)",
            ),
            c => bad(format!("data layout class {c}")),
        }
    }

    fn link(&self, p: &mut Cursor<'_>) -> Result<(String, Link), H5Error> {
        let version = p.u8()?;
        if version != 1 {
            return bad(format!("link message version {version}"));
        }
        let flags = p.u8()?;
        let kind = if flags & 0x08 != 0 { p.u8()? } else { 0 };
        if flags & 0x04 != 0 {
            p.take(8)?;
        }
        if flags & 0x10 != 0 {
            p.u8()?;
        }
        let len = p.uint(1 << (flags & 3))? as usize;
        let name = String::from_utf8(p.take(len)?.to_vec())
            .map_err(|_| H5Error("a link name that is not UTF-8".into()))?;
        let link = match kind {
            0 => Link::Hard(p.uint(self.offsets)?),
            1 => {
                let n = p.u16()? as usize;
                Link::Soft(
                    String::from_utf8(p.take(n)?.to_vec())
                        .map_err(|_| H5Error("a soft link that is not UTF-8".into()))?,
                )
            }
            k => return bad(format!("link type {k} (external links are not read)")),
        };
        Ok((name, link))
    }

    fn attribute(&self, p: &mut Cursor<'_>) -> Result<(String, Value), H5Error> {
        let version = p.u8()?;
        let _flags = p.u8()?;
        let name_len = p.u16()? as usize;
        let type_len = p.u16()? as usize;
        let space_len = p.u16()? as usize;
        let pad = |n: usize| if version == 1 { n.div_ceil(8) * 8 } else { n };
        match version {
            1 => {}
            2 => {}
            3 => {
                p.u8()?; // name encoding
            }
            v => return bad(format!("attribute message version {v}")),
        }
        let raw = p.take(pad(name_len))?;
        let name = &raw[..name_len.min(raw.len())];
        let end = name.iter().position(|&b| b == 0).unwrap_or(name.len());
        let name = String::from_utf8(name[..end].to_vec())
            .map_err(|_| H5Error("an attribute name that is not UTF-8".into()))?;
        let t = p.take(pad(type_len))?;
        let element = self.datatype(&mut Cursor { data: t, pos: 0 })?;
        let s = p.take(pad(space_len))?;
        let shape = self.dataspace(&mut Cursor { data: s, pos: 0 })?;
        let size = (element.size(self.offsets) as u64)
            .checked_mul(count_of(&shape)?)
            .ok_or_else(|| H5Error("an attribute too large".into()))?;
        let n = usize::try_from(size).map_err(|_| H5Error("an attribute too large".into()))?;
        let bytes = p.take(n)?.to_vec();
        Ok((
            name,
            Value {
                element,
                shape,
                bytes,
            },
        ))
    }
}

/// The element count of a shape (1 for a scalar), checked for overflow.
fn count_of(shape: &[u64]) -> Result<u64, H5Error> {
    shape
        .iter()
        .try_fold(1u64, |a, &d| a.checked_mul(d))
        .ok_or_else(|| H5Error("a dataset shape overflows".into()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hdf5::{Element, H5File};

    /// Keep: the reader reads what KoflCraft's own writer writes (groups,
    /// soft links, integer, float and fixed-string datasets and
    /// attributes). Breaks when a message is parsed at a wrong offset;
    /// the MurmelCraft fixture test covers variable-length strings only.
    #[test]
    fn reads_what_the_writer_writes() {
        let mut f = H5File::new();
        let root = f.root();
        let g = f.group(root, "VTKHDF");
        f.attr_str(g, "Type", "PolyData");
        f.attr_i64s(g, "Version", &[2, 4]);
        let p = f.dataset(g, "Points", Element::F64, &[2, 3]);
        let n = f.dataset(g, "N", Element::I64, &[1]);
        let s = f.dataset(g, "Names", Element::Str(8), &[2]);
        f.soft_link(root, "alias", "/VTKHDF/Points");
        let mut out = Vec::new();
        let mut w = f.write(&mut out).unwrap();
        w.begin(p).unwrap();
        for v in [0.5, 1.0, -2.0, 3.0, 4.0, 5.25] {
            w.f64(v).unwrap();
        }
        w.begin(n).unwrap();
        w.i64(-7).unwrap();
        w.begin(s).unwrap();
        w.str("inlet", 8).unwrap();
        w.str("wall", 8).unwrap();
        w.finish().unwrap();

        let h = H5::new(&out).unwrap();
        let vtk = h.object("/VTKHDF").unwrap();
        assert_eq!(h.strings(&vtk.attributes["Type"]).unwrap(), ["PolyData"]);
        assert_eq!(h.ints(&vtk.attributes["Version"]).unwrap(), [2, 4]);
        let points = h.dataset("/alias").unwrap();
        assert_eq!(points.shape, [2, 3]);
        assert_eq!(h.floats(&points).unwrap(), [0.5, 1.0, -2.0, 3.0, 4.0, 5.25]);
        assert_eq!(h.ints(&h.dataset("/VTKHDF/N").unwrap()).unwrap(), [-7]);
        assert_eq!(
            h.strings(&h.dataset("/VTKHDF/Names").unwrap()).unwrap(),
            ["inlet", "wall"]
        );
        assert!(h.dataset("/VTKHDF/Missing").is_err());
    }

    /// Keep: a damaged or truncated file is refused with a message, never
    /// a panic. Breaks when a length is trusted before it is checked.
    #[test]
    fn broken_files_are_refused() {
        let mut f = H5File::new();
        let root = f.root();
        let d = f.dataset(root, "x", Element::I64, &[3]);
        let mut out = Vec::new();
        let mut w = f.write(&mut out).unwrap();
        w.begin(d).unwrap();
        for v in [1, 2, 3] {
            w.i64(v).unwrap();
        }
        w.finish().unwrap();
        assert!(H5::new(b"not hdf5").is_err());
        for cut in [10, 40, out.len() / 2, out.len() - 1] {
            let r = H5::new(&out[..cut]).and_then(|h| h.dataset("/x").map(|_| ()));
            assert!(r.is_err(), "truncated at {cut} was read");
        }
        for i in 0..out.len() {
            let mut b = out.clone();
            b[i] ^= 0x5a;
            // any outcome but a panic: a flipped data byte reads as a value
            let _ = H5::new(&b).and_then(|h| h.dataset("/x").and_then(|v| h.ints(&v)));
        }
    }
}
