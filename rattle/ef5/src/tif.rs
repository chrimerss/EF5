//! Float32 GeoTIFFs in strips, plain or compressed with Deflate.

use crate::fail;
use std::fs::{self, File};
use std::io::Write;

/// Where a grid lies, and how it marks cells with no data.
#[derive(Clone, Default)]
pub struct Shape {
    pub cols: usize,
    pub rows: usize,
    pub cell: f64,
    pub left: f64,
    pub top: f64,
    pub right: f64,
    pub bottom: f64,
    pub none: f32,
    /// The GeoKeyDirectory, as it was read.
    pub keys: Vec<u8>,
}

#[derive(Default)]
pub struct Tif {
    pub shape: Shape,
    file: Vec<u8>,
    deflated: bool,
    strip_rows: usize,
    /// The offset and the length of each.
    strips: Vec<(usize, usize)>,
}

/// Some strips to decode into their part of a raster.
pub struct Decode<'a> {
    tif: &'a Tif,
    first: usize,
    out: &'a mut [f32],
}

fn at<const N: usize>(file: &[u8], offset: usize) -> [u8; N] {
    match file.get(offset..offset.saturating_add(N)) {
        Some(bytes) => {
            let mut out = [0; N];
            out.copy_from_slice(bytes);
            out
        }
        None => fail("a TIFF is cut short"),
    }
}

fn u16_at(file: &[u8], offset: usize) -> usize {
    u16::from_le_bytes(at(file, offset)) as usize
}

fn u32_at(file: &[u8], offset: usize) -> usize {
    u32::from_le_bytes(at(file, offset)) as usize
}

fn f64_at(file: &[u8], offset: usize) -> f64 {
    f64::from_le_bytes(at(file, offset))
}

impl Tif {
    /// It is `None` if the file can't be read.
    pub fn read(name: &str) -> Option<Tif> {
        let file = fs::read(name).ok()?;
        Some(Tif::parse(name, file))
    }

    pub fn parse(name: &str, file: Vec<u8>) -> Tif {
        if u32_at(&file, 0) != 0x002a_4949 {
            fail(&format!("{name} is not a little-endian TIFF"));
        }
        let mut shape = Shape { none: f32::NAN, ..Shape::default() };
        let (mut bits, mut samples, mut format, mut compression, mut predictor) = (1, 1, 1, 1, 1);
        let (mut scale, mut tie) = ((0.0, 0.0), (0.0, 0.0));
        let mut strip_rows = 0;
        let (mut offsets, mut lengths) = (Vec::new(), Vec::new());

        let directory = u32_at(&file, 4);
        for entry in 0..u16_at(&file, directory) {
            let start = directory + 2 + 12 * entry;
            let (tag, kind) = (u16_at(&file, start), u16_at(&file, start + 2));
            let count = u32_at(&file, start + 4);
            let width = match kind {
                3 => 2,
                4 => 4,
                12 => 8,
                _ => 1,
            };
            let data = if count * width <= 4 { start + 8 } else { u32_at(&file, start + 8) };
            let number = |i: usize| {
                if kind == 3 { u16_at(&file, data + 2 * i) } else { u32_at(&file, data + 4 * i) }
            };
            let bytes = || match file.get(data..data.saturating_add(count * width)) {
                Some(bytes) => bytes,
                None => fail("a TIFF is cut short"),
            };
            match tag {
                256 => shape.cols = number(0),
                257 => shape.rows = number(0),
                258 => bits = number(0),
                259 => compression = number(0),
                273 => offsets = (0..count).map(number).collect(),
                277 => samples = number(0),
                278 => strip_rows = number(0),
                279 => lengths = (0..count).map(number).collect(),
                317 => predictor = number(0),
                322 => fail(&format!("{name} is tiled")),
                339 => format = number(0),
                33550 => scale = (f64_at(&file, data), f64_at(&file, data + 8)),
                33922 => tie = (f64_at(&file, data + 24), f64_at(&file, data + 32)),
                34735 => shape.keys = bytes().to_vec(),
                42113 => {
                    let text = String::from_utf8_lossy(bytes()).to_string();
                    let number = text.trim_end_matches('\0').trim().parse::<f64>();
                    shape.none = number.unwrap_or(0.0) as f32;
                }
                _ => {}
            }
        }

        let known = compression == 1 || compression == 8 || compression == 32946;
        if bits != 32 || format != 3 || samples != 1 || predictor != 1 || !known {
            fail(&format!("{name} is not a plain or Deflate-compressed Float32 TIFF"));
        }
        if strip_rows == 0 || strip_rows > shape.rows {
            strip_rows = shape.rows;
        }
        let empty = shape.cols == 0 || shape.rows == 0;
        if empty || offsets.len() != lengths.len() || offsets.len() != shape.rows.div_ceil(strip_rows) {
            fail(&format!("{name} has the wrong number of strips"));
        }
        shape.cell = scale.0;
        shape.left = tie.0;
        shape.top = tie.1;
        shape.right = tie.0 + scale.0 * (shape.cols as f32) as f64;
        shape.bottom = tie.1 - scale.1 * (shape.rows as f32) as f64;
        Tif {
            shape,
            file,
            deflated: compression != 1,
            strip_rows,
            strips: offsets.into_iter().zip(lengths).collect(),
        }
    }

    /// Splits the work of decoding the grid into `raster`.
    pub fn decode<'a>(&'a self, raster: &'a mut [f32], parts: usize) -> Vec<Decode<'a>> {
        let strips = crate::pool::part_len(self.strips.len(), parts);
        raster
            .chunks_mut(strips * self.strip_rows * self.shape.cols)
            .enumerate()
            .map(|(i, out)| Decode { tif: self, first: i * strips, out })
            .collect()
    }

    pub fn cells(&self) -> usize {
        self.shape.cols * self.shape.rows
    }
}

impl Decode<'_> {
    /// A strip that can't be read becomes cells with no data.
    pub fn run(self) {
        let tif = self.tif;
        let len = tif.strip_rows * tif.shape.cols;
        let mut plain = vec![0u8; 4 * len];
        for (i, out) in self.out.chunks_mut(len).enumerate() {
            let (offset, count) = tif.strips[self.first + i];
            let size = 4 * out.len();
            let bytes = match tif.file.get(offset..offset.saturating_add(count)) {
                Some(strip) if tif.deflated => {
                    if pack::decompress(strip, &mut plain[..size]) { Some(&plain[..size]) } else { None }
                }
                Some(strip) => strip.get(..size),
                None => None,
            };
            match bytes {
                Some(bytes) => {
                    for (value, b) in out.iter_mut().zip(bytes.chunks_exact(4)) {
                        *value = f32::from_le_bytes([b[0], b[1], b[2], b[3]]);
                    }
                }
                None => out.fill(tif.shape.none),
            }
        }
    }
}

/// What EF5 writes where there is no node.
const NO_DATA: f32 = -9.0;
const BLOCK_ROWS: usize = 64;

/// A grid on its way to a file.
pub struct Output {
    pub name: String,
    /// One for each node.
    pub values: Vec<f32>,
    blocks: Vec<Block>,
}

/// Some rows, each compressed on its own.
#[derive(Default)]
struct Block {
    bytes: Vec<u8>,
    lengths: Vec<u32>,
}

pub struct Encode<'a> {
    values: &'a [f32],
    node_at: &'a [u32],
    cols: usize,
    level: u8,
    block: &'a mut Block,
}

impl Output {
    pub fn new(name: String, values: Vec<f32>) -> Output {
        Output { name, values, blocks: Vec::new() }
    }

    /// Splits the work of compressing it. `node_at` has the node of each cell.
    pub fn encode<'a>(&'a mut self, shape: &Shape, node_at: &'a [u32], level: u8) -> Vec<Encode<'a>> {
        self.blocks.clear();
        self.blocks.resize_with(shape.rows.div_ceil(BLOCK_ROWS), Block::default);
        let values = &self.values;
        self.blocks
            .iter_mut()
            .zip(node_at.chunks(BLOCK_ROWS * shape.cols))
            .map(|(block, node_at)| Encode { values, node_at, cols: shape.cols, level, block })
            .collect()
    }

    /// Writes the header, the strips and then the directory.
    pub fn write(&self, shape: &Shape) {
        let (mut offsets, mut lengths) = (Vec::new(), Vec::new());
        let mut end = 8usize;
        for block in &self.blocks {
            for &length in &block.lengths {
                offsets.extend_from_slice(&(end as u32).to_le_bytes());
                lengths.extend_from_slice(&length.to_le_bytes());
                end += length as usize;
            }
        }
        if end >= 1 << 32 {
            fail(&format!("{} would be too large for a TIFF", self.name));
        }
        let mut tail = Directory { start: end + end % 2, data: Vec::new(), entries: Vec::new() };
        let mut scale = Vec::new();
        for value in [shape.cell, shape.cell, 0.0] {
            scale.extend_from_slice(&value.to_le_bytes());
        }
        let mut tie = Vec::new();
        for value in [0.0, 0.0, 0.0, shape.left, shape.top, 0.0] {
            tie.extend_from_slice(&f64::to_le_bytes(value));
        }
        let none = format!("{NO_DATA:.6}\0");
        tail.number(256, shape.cols);
        tail.number(257, shape.rows);
        tail.number(258, 32);
        tail.number(259, 32946);
        tail.number(262, 1);
        tail.list(273, 4, shape.rows, &offsets);
        tail.number(277, 1);
        tail.number(278, 1);
        tail.list(279, 4, shape.rows, &lengths);
        tail.list(305, 2, 11, b"EF5 v1.3.3\0");
        tail.number(339, 3);
        tail.list(33550, 12, 3, &scale);
        tail.list(33922, 12, 6, &tie);
        if !shape.keys.is_empty() {
            tail.list(34735, 3, shape.keys.len() / 2, &shape.keys);
        }
        tail.list(42113, 2, none.len(), none.as_bytes());

        let directory = (tail.start + tail.data.len()) as u32;
        let mut head = vec![0x49, 0x49, 0x2a, 0];
        head.extend_from_slice(&directory.to_le_bytes());
        let mut last = vec![0u8; end % 2];
        last.append(&mut tail.data);
        last.extend_from_slice(&((tail.entries.len() / 12) as u16).to_le_bytes());
        last.append(&mut tail.entries);
        last.extend_from_slice(&[0; 4]);

        let written = File::create(&self.name).and_then(|mut file| {
            file.write_all(&head)?;
            for block in &self.blocks {
                file.write_all(&block.bytes)?;
            }
            file.write_all(&last)
        });
        if written.is_err() {
            fail(&format!("can't write {}", self.name));
        }
    }
}

impl Encode<'_> {
    pub fn run(self) {
        let mut row = Vec::with_capacity(4 * self.cols);
        for nodes in self.node_at.chunks(self.cols) {
            row.clear();
            for &node in nodes {
                let value = if node == crate::NONE { NO_DATA } else { self.values[node as usize] };
                row.extend_from_slice(&value.to_le_bytes());
            }
            let length = pack::compress(&row, self.level, &mut self.block.bytes);
            self.block.lengths.push(length as u32);
        }
    }
}

/// A TIFF's directory, and the data that doesn't fit in it.
struct Directory {
    start: usize,
    data: Vec<u8>,
    entries: Vec<u8>,
}

impl Directory {
    fn entry(&mut self, tag: u16, kind: u16, count: usize, value: [u8; 4]) {
        self.entries.extend_from_slice(&tag.to_le_bytes());
        self.entries.extend_from_slice(&kind.to_le_bytes());
        self.entries.extend_from_slice(&(count as u32).to_le_bytes());
        self.entries.extend_from_slice(&value);
    }

    fn number(&mut self, tag: u16, value: usize) {
        self.entry(tag, 4, 1, (value as u32).to_le_bytes());
    }

    fn list(&mut self, tag: u16, kind: u16, count: usize, bytes: &[u8]) {
        if bytes.len() <= 4 {
            let mut value = [0; 4];
            value[..bytes.len()].copy_from_slice(bytes);
            return self.entry(tag, kind, count, value);
        }
        let offset = (self.start + self.data.len()) as u32;
        self.data.extend_from_slice(bytes);
        self.data.resize(self.data.len().next_multiple_of(8), 0);
        self.entry(tag, kind, count, offset.to_le_bytes());
    }
}
