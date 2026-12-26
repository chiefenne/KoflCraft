//! STL files: both forms, what is accepted and what is refused.

use mesh_query::stl::{Stl, read};

const TWO: &str = "solid inlet face
  facet normal 0 0 1
    outer loop
      vertex 0 0 0.5
      vertex 1 0 0.5
      vertex 1 1 0.5
    endloop
  endfacet
endsolid inlet face
solid
  facet normal 0 0 1
    outer loop
      vertex 0 0 0.5
      vertex 1 1 0.5
      vertex 0 1 0.5
    endloop
  endfacet
endsolid
";

fn binary(s: &Stl) -> Vec<u8> {
    let mut b = b"solid, says the header of a binary file".to_vec();
    b.resize(80, b' ');
    b.extend((s.triangles.len() as u32).to_le_bytes());
    for (t, tag) in s.triangles.iter().zip(&s.tags) {
        b.extend([0; 12]);
        for x in t.iter().flatten() {
            b.extend((*x as f32).to_le_bytes());
        }
        b.extend((*tag as u16).to_le_bytes());
    }
    b
}

/// Invariant: both forms give the same triangles, an ASCII file names its
/// solids and a binary file keeps its attributes, although its header
/// begins with `solid`.
#[test]
fn both_forms_read_the_same() {
    let a = read(TWO.as_bytes()).unwrap();
    assert_eq!(a.triangles.len(), 2);
    assert_eq!(a.triangles[1][2], [0.0, 1.0, 0.5]);
    assert_eq!(a.solids, ["inlet face", ""]);
    assert_eq!((a.tags.as_slice(), a.other_end), ([0, 1].as_slice(), None));
    let b = read(&binary(&a)).unwrap();
    assert_eq!((&b.triangles, &b.tags), (&a.triangles, &a.tags));
    assert!(b.solids.is_empty());
}

/// Invariant: the ways exporters write ASCII all read the same: a byte
/// order mark, Windows line ends, capitals, `end solid`, everything on one
/// line. A solid that ends under another name is read and reported.
#[test]
fn the_dialects_read_the_same() {
    let want = read(TWO.as_bytes()).unwrap();
    let words = TWO.split_whitespace().collect::<Vec<_>>().join(" ");
    for text in [
        format!("\u{feff}{TWO}"),
        TWO.replace('\n', "\r\n"),
        TWO.replace("endsolid", "end solid"),
        TWO.replace("facet normal", "FACET NORMAL")
            .replace("vertex", "Vertex"),
        words,
    ] {
        assert_eq!(read(text.as_bytes()).unwrap(), want, "{text}");
    }
    let other = read(TWO.replace("endsolid inlet face", "endsolid x").as_bytes()).unwrap();
    assert_eq!(other.triangles, want.triangles);
    assert_eq!(other.other_end, Some(9));
}

/// Invariant: a broken file is an error that names the line, never a panic
/// and never a shorter surface.
#[test]
fn broken_files_are_refused() {
    let line = |text: &str| read(text.as_bytes()).unwrap_err().line;
    assert_eq!(line(""), None);
    assert_eq!(line("solid x\n"), None);
    assert_eq!(line(&TWO[..TWO.len() - 60]), None);
    assert_eq!(line("facet normal 0 0 1"), Some(1));
    assert_eq!(
        line(&TWO.replacen("vertex 1 0", "vertex nan 0", 1)),
        Some(5)
    );
    assert_eq!(line(&TWO.replacen("    endloop\n", "", 1)), Some(7));
    assert_eq!(line(&TWO.replacen("0 0 0.5", "0 0 0.5 7", 1)), Some(4));
    let good = binary(&read(TWO.as_bytes()).unwrap());
    assert!(read(&good[..good.len() - 1]).is_err());
    let mut wild = good.clone();
    wild[80..84].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(read(&wild).is_err());
    let mut nan = good;
    nan[96..100].copy_from_slice(&f32::NAN.to_le_bytes());
    assert!(read(&nan).is_err());
}
