//! A light picture of a closed surface (SVG with an embedded palette PNG):
//! one view from above-front-right and three axis views, each triangle in
//! the colour of its group with a little shading, group borders outlined,
//! labels drawn as text. Used for the plan of `kofl mesh --mesher auto`
//! (which region gets hexahedra, which polyhedra), so an engineer sees it
//! in any browser in a moment; a picture of every triangle as an SVG
//! polygon was 7.9 MB on the Manifold and too slow to open.
//!
//! The PNG is written here (zlib with one fixed-Huffman deflate block,
//! runs as distance-1 matches, RFC 1950/1951, PNG specification), since a
//! picture of a few flat colours needs nothing more.

use std::fmt::Write as _;

use mesh_core::geometry::Vec3;

/// What a picture shows.
pub struct Scene<'a> {
    pub points: &'a [Vec3],
    pub triangles: &'a [[usize; 3]],
    /// The group (index into `colours`) of each triangle.
    pub group: &'a [usize],
    /// RGB of each group.
    pub colours: &'a [[u8; 3]],
    /// Text at a point (a region's number at its centre).
    pub labels: &'a [(String, Vec3)],
    pub title: &'a str,
    /// Lines under the views: a colour box (or none) and its text.
    pub legend: &'a [(Option<[u8; 3]>, String)],
}

const SHADES: usize = 8;
const PANEL_W: usize = 440;
const PANEL_H: usize = 330;
const MARGIN: f64 = 14.0;
const OUTLINE: u8 = 1;

/// A view: screen right and up, and the direction towards the viewer.
struct View {
    name: &'static str,
    right: Vec3,
    up: Vec3,
    toward: Vec3,
}

fn unit(v: Vec3) -> Vec3 {
    v / v.length()
}

fn views() -> [View; 4] {
    let toward = unit(Vec3::new(1.0, -1.0, 0.8));
    let right = unit(Vec3::new(0.0, 0.0, 1.0).cross(toward));
    let up = toward.cross(right);
    let axis = |name, right: Vec3, up: Vec3| View {
        name,
        right,
        up,
        toward: right.cross(up),
    };
    [
        View {
            name: "view from front right above",
            right,
            up,
            toward,
        },
        axis(
            "from above (z)",
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ),
        axis(
            "from the front (y)",
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ),
        axis(
            "from the side (x)",
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ),
    ]
}

/// One rendered panel: palette indices and the screen map of a point.
struct Panel {
    pixels: Vec<u8>,
    scale: f64,
    offset: (f64, f64),
    lo: (f64, f64),
}

impl Panel {
    fn screen(&self, v: &View, p: Vec3) -> (f64, f64) {
        (
            self.offset.0 + (p.dot(v.right) - self.lo.0) * self.scale,
            self.offset.1 - (p.dot(v.up) - self.lo.1) * self.scale,
        )
    }
}

fn render(scene: &Scene, v: &View) -> Panel {
    let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
    for p in scene.points {
        let (x, y) = (p.dot(v.right), p.dot(v.up));
        lo = (lo.0.min(x), lo.1.min(y));
        hi = (hi.0.max(x), hi.1.max(y));
    }
    let (w, h) = ((hi.0 - lo.0).max(1e-300), (hi.1 - lo.1).max(1e-300));
    let scale = ((PANEL_W as f64 - 2.0 * MARGIN) / w).min((PANEL_H as f64 - 2.0 * MARGIN) / h);
    let offset = (
        (PANEL_W as f64 - w * scale) / 2.0,
        (PANEL_H as f64 + h * scale) / 2.0,
    );
    let panel = Panel {
        pixels: vec![0; PANEL_W * PANEL_H],
        scale,
        offset,
        lo,
    };
    let mut depth = vec![f64::NEG_INFINITY; PANEL_W * PANEL_H];
    let mut owner = vec![usize::MAX; PANEL_W * PANEL_H];
    let mut pixels = panel.pixels.clone();
    let light = unit(v.toward + v.up * 0.6 + v.right * 0.3);
    for (t, tri) in scene.triangles.iter().enumerate() {
        let p = tri.map(|i| scene.points[i]);
        let n = (p[1] - p[0]).cross(p[2] - p[0]);
        let len = n.length();
        if len == 0.0 {
            continue;
        }
        let lit = 0.35 + 0.65 * (n.dot(light) / len).abs();
        let shade = ((lit * SHADES as f64) as usize).min(SHADES - 1);
        let colour = 2 + (scene.group[t] % 30) * SHADES + shade;
        let s = p.map(|q| panel.screen(v, q));
        let z = p.map(|q| q.dot(v.toward));
        let area = (s[1].0 - s[0].0) * (s[2].1 - s[0].1) - (s[2].0 - s[0].0) * (s[1].1 - s[0].1);
        if area.abs() < 1e-12 {
            continue;
        }
        let x0 = s
            .iter()
            .map(|q| q.0)
            .fold(f64::MAX, f64::min)
            .floor()
            .max(0.0) as usize;
        let x1 = (s.iter().map(|q| q.0).fold(f64::MIN, f64::max).ceil() as usize).min(PANEL_W - 1);
        let y0 = s
            .iter()
            .map(|q| q.1)
            .fold(f64::MAX, f64::min)
            .floor()
            .max(0.0) as usize;
        let y1 = (s.iter().map(|q| q.1).fold(f64::MIN, f64::max).ceil() as usize).min(PANEL_H - 1);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
                let edge = |a: (f64, f64), b: (f64, f64)| {
                    ((b.0 - a.0) * (py - a.1) - (b.1 - a.1) * (px - a.0)) / area
                };
                let w0 = edge(s[1], s[2]);
                let w1 = edge(s[2], s[0]);
                let w2 = edge(s[0], s[1]);
                if w0 < 0.0 || w1 < 0.0 || w2 < 0.0 {
                    continue;
                }
                let d = w0 * z[0] + w1 * z[1] + w2 * z[2];
                let k = y * PANEL_W + x;
                if d > depth[k] {
                    depth[k] = d;
                    owner[k] = scene.group[t];
                    pixels[k] = colour as u8;
                }
            }
        }
    }
    // outline where the group changes (and along the silhouette)
    let mut out = pixels.clone();
    for y in 0..PANEL_H {
        for x in 0..PANEL_W {
            let k = y * PANEL_W + x;
            if owner[k] == usize::MAX {
                continue;
            }
            let differs = |xx: usize, yy: usize| owner[yy * PANEL_W + xx] != owner[k];
            if (x > 0 && differs(x - 1, y))
                || (x + 1 < PANEL_W && differs(x + 1, y))
                || (y > 0 && differs(x, y - 1))
                || (y + 1 < PANEL_H && differs(x, y + 1))
            {
                out[k] = OUTLINE;
            }
        }
    }
    Panel {
        pixels: out,
        ..panel
    }
}

/// The SVG of the scene.
pub fn svg(scene: &Scene) -> String {
    let views = views();
    let panels: Vec<Panel> = views.iter().map(|v| render(scene, v)).collect();
    let (width, height) = (2 * PANEL_W, 2 * PANEL_H);
    let mut image = vec![0u8; width * height];
    for (i, panel) in panels.iter().enumerate() {
        let (ox, oy) = ((i % 2) * PANEL_W, (i / 2) * PANEL_H);
        for y in 0..PANEL_H {
            let row = (oy + y) * width + ox;
            image[row..row + PANEL_W]
                .copy_from_slice(&panel.pixels[y * PANEL_W..(y + 1) * PANEL_W]);
        }
    }
    let mut palette = vec![[255u8, 255, 255], [60, 60, 60]];
    for g in 0..30 {
        let c = scene.colours.get(g).copied().unwrap_or([160, 160, 160]);
        for s in 0..SHADES {
            let f = (s as f64 + 0.5) / SHADES as f64;
            palette.push(c.map(|x| (x as f64 * (0.45 + 0.65 * f)).min(255.0) as u8));
        }
    }
    let png = png_indexed(width, height, &palette, &image);
    let top = 34.0;
    let legend_h = 22.0 * scene.legend.len() as f64 + 16.0;
    let total_h = top + height as f64 + legend_h;
    let mut s = String::new();
    let _ = write!(
        s,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{total_h:.0}\" viewBox=\"0 0 {width} {total_h:.0}\" font-family=\"sans-serif\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n<text x=\"14\" y=\"22\" font-size=\"16\" font-weight=\"bold\">{}</text>\n<image x=\"0\" y=\"{top}\" width=\"{width}\" height=\"{height}\" href=\"data:image/png;base64,{}\"/>\n",
        escape(scene.title),
        base64(&png)
    );
    for (i, (panel, v)) in panels.iter().zip(&views).enumerate() {
        let (ox, oy) = (((i % 2) * PANEL_W) as f64, top + ((i / 2) * PANEL_H) as f64);
        let _ = writeln!(
            s,
            "<text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\" fill=\"#555555\">{}</text>",
            ox + 8.0,
            oy + 16.0,
            v.name
        );
        for (text, at) in scene.labels {
            let (x, y) = panel.screen(v, *at);
            let _ = writeln!(
                s,
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"15\" font-weight=\"bold\" text-anchor=\"middle\" dominant-baseline=\"middle\" fill=\"#000000\" stroke=\"#ffffff\" stroke-width=\"3\" paint-order=\"stroke\">{}</text>",
                ox + x,
                oy + y,
                escape(text)
            );
        }
    }
    for (i, (colour, text)) in scene.legend.iter().enumerate() {
        let y = top + height as f64 + 22.0 * i as f64 + 20.0;
        let x = if let Some(c) = colour {
            let _ = writeln!(
                s,
                "<rect x=\"14\" y=\"{:.0}\" width=\"14\" height=\"14\" fill=\"#{:02x}{:02x}{:02x}\" stroke=\"#3c3c3c\"/>",
                y - 11.0,
                c[0],
                c[1],
                c[2]
            );
            36.0
        } else {
            14.0
        };
        let _ = writeln!(
            s,
            "<text x=\"{x}\" y=\"{y:.0}\" font-size=\"13\">{}</text>",
            escape(text)
        );
    }
    s.push_str("</svg>\n");
    s
}

/// The surface of a scene as a VTU of triangles with integer cell data
/// (for MurmelCraft or ParaView), e.g. `Region` and `Hexahedra` (1 where
/// the region is swept).
pub fn surface_vtu(
    points: &[Vec3],
    triangles: &[[usize; 3]],
    fields: &[(&str, &[usize])],
    out: &mut dyn std::io::Write,
) -> std::io::Result<()> {
    crate::vtu_points(points, triangles.len(), out)?;
    let flat: Vec<usize> = triangles.iter().flatten().copied().collect();
    crate::write_array(out, "connectivity", &flat)?;
    let offsets: Vec<usize> = (1..=triangles.len()).map(|k| 3 * k).collect();
    crate::write_array(out, "offsets", &offsets)?;
    crate::start_array(out, "UInt8", "types")?;
    crate::write_ids(out, &vec![5; triangles.len()], false)?;
    crate::end_array(out)?;
    writeln!(out, "      </Cells>\n      <CellData>")?;
    for (name, values) in fields {
        crate::write_array(out, name, values)?;
    }
    writeln!(out, "      </CellData>")?;
    crate::end_vtu(out)
}

fn escape(t: &str) -> String {
    t.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn base64(data: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for chunk in data.chunks(3) {
        let b = [
            chunk[0],
            chunk.get(1).copied().unwrap_or(0),
            chunk.get(2).copied().unwrap_or(0),
        ];
        let n = (u32::from(b[0]) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]);
        for k in 0..4 {
            if k <= chunk.len() {
                out.push(A[((n >> (18 - 6 * k)) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

fn crc32(data: &[u8]) -> u32 {
    let mut c = 0xffff_ffffu32;
    for &b in data {
        c ^= u32::from(b);
        for _ in 0..8 {
            c = if c & 1 != 0 {
                0xedb8_8320 ^ (c >> 1)
            } else {
                c >> 1
            };
        }
    }
    !c
}

fn adler32(data: &[u8]) -> u32 {
    let (mut a, mut b) = (1u32, 0u32);
    for &x in data {
        a = (a + u32::from(x)) % 65521;
        b = (b + a) % 65521;
    }
    (b << 16) | a
}

/// Bits written least significant first, as deflate packs them.
struct Bits {
    out: Vec<u8>,
    acc: u64,
    n: u32,
}

impl Bits {
    fn put(&mut self, value: u32, count: u32) {
        self.acc |= u64::from(value) << self.n;
        self.n += count;
        while self.n >= 8 {
            self.out.push(self.acc as u8);
            self.acc >>= 8;
            self.n -= 8;
        }
    }

    /// A Huffman code, which deflate stores most significant bit first.
    fn code(&mut self, code: u32, count: u32) {
        let mut r = 0;
        for i in 0..count {
            r |= ((code >> i) & 1) << (count - 1 - i);
        }
        self.put(r, count);
    }

    fn literal(&mut self, v: u32) {
        match v {
            0..=143 => self.code(0x30 + v, 8),
            144..=255 => self.code(0x190 + v - 144, 9),
            256..=279 => self.code(v - 256, 7),
            _ => self.code(0xc0 + v - 280, 8),
        }
    }

    fn finish(mut self) -> Vec<u8> {
        if self.n > 0 {
            self.out.push(self.acc as u8);
        }
        self.out
    }
}

/// Deflate (one fixed-Huffman block) with runs of a byte as distance-1
/// matches.
fn deflate(data: &[u8]) -> Vec<u8> {
    const BASE: [u32; 29] = [
        3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
        131, 163, 195, 227, 258,
    ];
    const EXTRA: [u32; 29] = [
        0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
    ];
    let mut bits = Bits {
        out: Vec::new(),
        acc: 0,
        n: 0,
    };
    bits.put(1, 1); // final block
    bits.put(1, 2); // fixed Huffman codes
    let mut i = 0;
    while i < data.len() {
        let mut run = 0;
        if i > 0 {
            while i + run < data.len() && run < 258 && data[i + run] == data[i - 1] {
                run += 1;
            }
        }
        if run >= 3 {
            let len = run as u32;
            let k = BASE.iter().rposition(|&b| b <= len).unwrap_or(0);
            bits.literal(257 + k as u32);
            bits.put(len - BASE[k], EXTRA[k]);
            bits.code(0, 5); // distance 1
            i += run;
        } else {
            bits.literal(u32::from(data[i]));
            i += 1;
        }
    }
    bits.literal(256);
    bits.finish()
}

fn chunk(png: &mut Vec<u8>, kind: &[u8; 4], body: &[u8]) {
    png.extend_from_slice(&(body.len() as u32).to_be_bytes());
    let start = png.len();
    png.extend_from_slice(kind);
    png.extend_from_slice(body);
    let crc = crc32(&png[start..]);
    png.extend_from_slice(&crc.to_be_bytes());
}

/// A PNG of palette indices (8 bits per pixel).
fn png_indexed(width: usize, height: usize, palette: &[[u8; 3]], pixels: &[u8]) -> Vec<u8> {
    let mut png = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut header = Vec::new();
    header.extend_from_slice(&(width as u32).to_be_bytes());
    header.extend_from_slice(&(height as u32).to_be_bytes());
    header.extend_from_slice(&[8, 3, 0, 0, 0]);
    chunk(&mut png, b"IHDR", &header);
    let plte: Vec<u8> = palette.iter().flatten().copied().collect();
    chunk(&mut png, b"PLTE", &plte);
    let mut raw = Vec::with_capacity((width + 1) * height);
    for row in pixels.chunks(width) {
        raw.push(0);
        raw.extend_from_slice(row);
    }
    let mut z = vec![0x78, 0x01];
    z.extend(deflate(&raw));
    z.extend_from_slice(&adler32(&raw).to_be_bytes());
    chunk(&mut png, b"IDAT", &z);
    chunk(&mut png, b"IEND", &[]);
    png
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keep: the deflate stream, the checksums and the base64 are written
    /// here, so a reader must get the pixels back; a run longer than 258
    /// and runs across rows are the cases a run coder gets wrong.
    #[test]
    fn png_pixels_survive_the_encoder() {
        let (w, h) = (300, 4);
        let mut pixels = vec![0u8; w * h];
        for (k, p) in pixels.iter_mut().enumerate() {
            *p = if k % 300 < 280 { 3 } else { (k % 7) as u8 };
        }
        let png = png_indexed(w, h, &[[0, 0, 0]; 8], &pixels);
        assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n");
        // inflate the IDAT body by hand: fixed codes only
        let start = png.windows(4).position(|x| x == b"IDAT").unwrap();
        let len = u32::from_be_bytes(png[start - 4..start].try_into().unwrap()) as usize;
        let z = &png[start + 4..start + 4 + len];
        let raw = inflate_fixed(&z[2..z.len() - 4]);
        assert_eq!(raw.len(), (w + 1) * h);
        let back: Vec<u8> = raw.chunks(w + 1).flat_map(|r| r[1..].to_vec()).collect();
        assert_eq!(back, pixels);
        assert_eq!(
            u32::from_be_bytes(z[z.len() - 4..].try_into().unwrap()),
            adler32(&raw)
        );
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
        assert_eq!(base64(b"Man"), "TWFu");
        assert_eq!(base64(b"Ma"), "TWE=");
    }

    /// A reader of fixed-Huffman deflate with distance-1 matches only.
    fn inflate_fixed(data: &[u8]) -> Vec<u8> {
        let mut pos = 0usize;
        let mut bit = |n: u32| -> u32 {
            let mut v = 0;
            for i in 0..n {
                let b = (data[pos / 8] >> (pos % 8)) & 1;
                v |= u32::from(b) << i;
                pos += 1;
            }
            v
        };
        assert_eq!(bit(1), 1);
        assert_eq!(bit(2), 1);
        let mut out: Vec<u8> = Vec::new();
        const BASE: [u32; 29] = [
            3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99,
            115, 131, 163, 195, 227, 258,
        ];
        const EXTRA: [u32; 29] = [
            0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
        ];
        loop {
            // read a fixed code most significant bit first
            let mut code = 0u32;
            let mut len = 0;
            let sym = loop {
                code = (code << 1) | bit(1);
                len += 1;
                match len {
                    7 if code <= 0x17 => break code + 256,
                    8 if (0x30..=0xbf).contains(&code) => break code - 0x30,
                    8 if (0xc0..=0xc7).contains(&code) => break code - 0xc0 + 280,
                    9 if (0x190..=0x1ff).contains(&code) => break code - 0x190 + 144,
                    _ => {}
                }
            };
            match sym {
                0..=255 => out.push(sym as u8),
                256 => break,
                _ => {
                    let k = (sym - 257) as usize;
                    let n = BASE[k] + bit(EXTRA[k]);
                    let mut d = 0;
                    for _ in 0..5 {
                        d = (d << 1) | bit(1);
                    }
                    assert_eq!(d, 0, "distance 1 only");
                    let last = *out.last().unwrap();
                    out.extend(std::iter::repeat_n(last, n as usize));
                }
            }
        }
        out
    }
}
