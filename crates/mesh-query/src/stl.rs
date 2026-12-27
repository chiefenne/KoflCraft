//! STL files (triangles), ASCII and binary.
//!
//! A file is binary when its size is exactly 84 + 50 n for the count n it
//! declares; an ASCII file may begin with `solid` as well, and so may the
//! header of a binary one, so the size decides. ASCII is read by its
//! words, whatever the lines and the case, with or without a byte order
//! mark; a solid may end with `endsolid` or, as some exporters write it,
//! `end solid`. The stored normals are not used: the direction of a
//! triangle is that of its corners (right-hand rule).
//!
//! Every broken input ends in an [`StlError`] with the line where there is
//! one. The room a file asks for is bounded by its size.

use crate::Triangle;

/// The triangles of an STL file, with the solids an ASCII file names.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stl {
    /// The triangles, in file order.
    pub triangles: Vec<Triangle>,
    /// Of every triangle, the number of its solid in an ASCII file, the
    /// 16-bit attribute in a binary one.
    pub tags: Vec<u32>,
    /// The names of the solids of an ASCII file, in file order (empty for
    /// one without a name); none for a binary file.
    pub solids: Vec<String>,
    /// The first line that ends a solid under another name than it began
    /// with. Harmless for the triangles, but a sign of a file put together
    /// by hand; the caller decides.
    pub other_end: Option<usize>,
}

/// What is wrong with an STL file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StlError {
    /// The line of an ASCII file, from 1.
    pub line: Option<usize>,
    /// What is wrong, in words.
    pub reason: String,
}

impl std::fmt::Display for StlError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.line {
            Some(n) => write!(f, "STL line {n}: {}", self.reason),
            None => write!(f, "STL: {}", self.reason),
        }
    }
}

impl std::error::Error for StlError {}

fn wrong(line: Option<usize>, reason: impl Into<String>) -> StlError {
    StlError {
        line,
        reason: reason.into(),
    }
}

/// Reads the bytes of an STL file. A file without a triangle is read too.
pub fn read(bytes: &[u8]) -> Result<Stl, StlError> {
    if let Some((head, records)) = bytes.split_at_checked(84)
        && let [.., a, b, c, d] = *head
    {
        let n = u32::from_le_bytes([a, b, c, d]) as usize;
        if n.checked_mul(50) == Some(records.len()) {
            return binary(records);
        }
    }
    let text = std::str::from_utf8(bytes)
        .map_err(|_| wrong(None, "expected ASCII STL or a matching binary facet count"))?;
    ascii(text.trim_start_matches('\u{feff}'))
}

fn binary(records: &[u8]) -> Result<Stl, StlError> {
    let (records, _) = records.as_chunks::<50>();
    let mut out = Stl {
        triangles: Vec::with_capacity(records.len()),
        tags: Vec::with_capacity(records.len()),
        ..Stl::default()
    };
    for (i, r) in records.iter().enumerate() {
        let t: Triangle = std::array::from_fn(|v| {
            std::array::from_fn(|k| {
                let o = 12 + 12 * v + 4 * k;
                f64::from(f32::from_le_bytes([r[o], r[o + 1], r[o + 2], r[o + 3]]))
            })
        });
        if !t.iter().flatten().all(|x| x.is_finite()) {
            return Err(wrong(
                None,
                format!("triangle {i} has a coordinate that is not finite"),
            ));
        }
        out.triangles.push(t);
        out.tags.push(u32::from(u16::from_le_bytes([r[48], r[49]])));
    }
    Ok(out)
}

/// The words of a text with their line numbers, and the rest of a line for
/// the names of solids.
struct Words<'a> {
    text: &'a str,
    line: usize,
}

impl<'a> Words<'a> {
    fn skip_space(&mut self) {
        let rest = self.text.trim_start();
        let gone = &self.text[..self.text.len() - rest.len()];
        self.line += gone.bytes().filter(|&b| b == b'\n').count();
        self.text = rest;
    }

    fn peek(&mut self) -> Option<&'a str> {
        self.skip_space();
        let end = self
            .text
            .find(char::is_whitespace)
            .unwrap_or(self.text.len());
        (end > 0).then(|| &self.text[..end])
    }

    fn next(&mut self) -> Option<&'a str> {
        let w = self.peek()?;
        self.text = &self.text[w.len()..];
        Some(w)
    }

    /// The next word is `word` in any case: taken, or an error.
    fn expect(&mut self, word: &str) -> Result<(), StlError> {
        match self.next() {
            Some(w) if w.eq_ignore_ascii_case(word) => Ok(()),
            Some(w) => Err(wrong(
                Some(self.line),
                format!("expected `{word}`, found `{w}`"),
            )),
            None => Err(wrong(None, format!("the file ends before `{word}`"))),
        }
    }

    fn numbers(&mut self) -> Result<[f64; 3], StlError> {
        let mut out = [0.0; 3];
        for x in &mut out {
            let w = self
                .next()
                .ok_or_else(|| wrong(None, "the file ends inside a triangle"))?;
            *x = w
                .parse::<f64>()
                .ok()
                .filter(|y| y.is_finite())
                .ok_or_else(|| {
                    wrong(
                        Some(self.line),
                        format!("expected three finite coordinates, found `{w}`"),
                    )
                })?;
        }
        Ok(out)
    }

    /// The name after `solid` or, with `end`, after `endsolid`: the rest of
    /// the line, but not a first facet or a next solid on the same line.
    fn name(&mut self, end: bool) -> String {
        let stop = self.text.find('\n').unwrap_or(self.text.len());
        let line = &self.text[..stop];
        let words: Vec<(usize, &str)> = line
            .split_whitespace()
            .map(|w| (w.as_ptr() as usize - line.as_ptr() as usize, w))
            .collect();
        let is = |k: usize, word: &str| {
            words
                .get(k)
                .is_some_and(|(_, w)| w.eq_ignore_ascii_case(word))
        };
        let facet = (0..words.len()).find(|&k| is(k, "facet") && is(k + 1, "normal"));
        let next = (0..facet.unwrap_or(0)).find(|&k| end && is(k, "solid"));
        let stop = next.or(facet).map_or(line.len(), |k| words[k].0);
        self.text = &self.text[stop..];
        line[..stop].trim().to_string()
    }
}

fn ascii(text: &str) -> Result<Stl, StlError> {
    let mut words = Words { text, line: 1 };
    let mut out = Stl::default();
    let mut any = false;
    while words.peek().is_some() {
        words.expect("solid")?;
        any = true;
        let tag = out.solids.len() as u32;
        let name = words.name(false);
        loop {
            match words.next() {
                Some(w) if w.eq_ignore_ascii_case("facet") => {}
                Some(w) if w.eq_ignore_ascii_case("endsolid") => break,
                Some(w) if w.eq_ignore_ascii_case("end") => {
                    words.expect("solid")?;
                    break;
                }
                Some(w) => {
                    return Err(wrong(
                        Some(words.line),
                        format!("expected `facet normal` or `endsolid`, found `{w}`"),
                    ));
                }
                None => return Err(wrong(None, "the file ends without `endsolid`")),
            }
            words.expect("normal")?;
            words.numbers()?;
            words.expect("outer")?;
            words.expect("loop")?;
            let mut t = [[0.0; 3]; 3];
            for corner in &mut t {
                words.expect("vertex")?;
                *corner = words.numbers()?;
            }
            words.expect("endloop")?;
            words.expect("endfacet")?;
            out.triangles.push(t);
            out.tags.push(tag);
        }
        let line = words.line;
        let end = words.name(true);
        if !end.is_empty() && end != name {
            out.other_end.get_or_insert(line);
        }
        out.solids.push(name);
    }
    if any {
        Ok(out)
    } else {
        Err(wrong(None, "the file is empty"))
    }
}
