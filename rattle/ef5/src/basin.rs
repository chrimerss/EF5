//! Finds the cells that drain to the gauges.

use crate::control::{Block, Control};
use crate::tif::Shape;
use crate::{NONE, fail, pool};
use std::collections::HashMap;

/// Eastwards and southwards, for the directions from 1 for east counterclockwise to 8. 0 is no direction.
const EAST: [i64; 9] = [0, 1, 1, 0, -1, -1, -1, 0, 1];
const SOUTH: [i64; 9] = [0, 0, -1, -1, -1, 0, 1, 1, 1];

/// The grids that say where water flows.
pub struct Terrain {
    pub shape: Shape,
    pub height: Vec<f32>,
    pub accum: Vec<f32>,
    /// The direction in which each cell drains, or 0 if it has none.
    pub flow: Vec<u8>,
}

/// The cells of the basin, in the order in which EF5 numbers its nodes: those that drain straight into a
/// cell have consecutive numbers.
pub struct Basin {
    pub cells: Vec<u32>,
    /// The node that each drains into, or `NONE`.
    pub down: Vec<u32>,
    /// The first of the nodes that drain into each, and how many there are.
    pub child: Vec<u32>,
    pub children: Vec<u8>,
}

impl Terrain {
    /// The cell that `cell` drains into, if it is in the grid.
    pub fn next(&self, cell: usize) -> Option<usize> {
        neighbour(&self.shape, cell, self.flow[cell] as usize)
    }
}

fn neighbour(shape: &Shape, cell: usize, dir: usize) -> Option<usize> {
    let x = (cell % shape.cols) as i64 + EAST[dir];
    let y = (cell / shape.cols) as i64 + SOUTH[dir];
    if x < 0 || y < 0 || x >= shape.cols as i64 || y >= shape.rows as i64 {
        return None;
    }
    Some(y as usize * shape.cols + x as usize)
}

/// A direction as EF5 or ESRI writes it. 9 stands for one that isn't valid.
fn direction(value: f32, esri: bool) -> u8 {
    let code = value as i32;
    if !esri {
        return if code >= 1 && code <= 8 { code as u8 } else { 9 };
    }
    match code {
        1 => 1,
        2 => 8,
        4 => 7,
        8 => 6,
        16 => 5,
        32 => 4,
        64 => 3,
        128 => 2,
        _ => 9,
    }
}

/// Cells with no data in one of the grids get no direction. `none` has the no-data values of the heights,
/// the directions and the flow accumulation.
pub fn directions(
    height: &[f32],
    towards: &[f32],
    accum: &[f32],
    none: [f32; 3],
    esri: bool,
    threads: usize,
) -> Vec<u8> {
    let mut flow = vec![0u8; height.len()];
    let len = pool::part_len(flow.len(), threads * 8);
    pool::run(threads, flow.chunks_mut(len).enumerate().collect(), |(part, flow)| {
        let start = part * len;
        for (i, flow) in flow.iter_mut().enumerate() {
            let (h, d, a) = (height[start + i], towards[start + i], accum[start + i]);
            if d != none[1] && d as i32 != 0 && h != none[0] && a != none[2] {
                *flow = direction(d, esri);
            }
        }
    });
    if flow.contains(&9) {
        fail("the drainage direction map has invalid values");
    }
    flow
}

/// A bit for each direction from which water flows into each cell.
fn sources(terrain: &Terrain, threads: usize) -> Vec<u8> {
    let cols = terrain.shape.cols;
    let mut into = vec![0u8; terrain.flow.len()];
    let len = pool::part_len(terrain.shape.rows, threads * 8) * cols;
    pool::run(threads, into.chunks_mut(len).enumerate().collect(), |(part, into)| {
        for (i, into) in into.iter_mut().enumerate() {
            for dir in 1..=8 {
                if let Some(up) = neighbour(&terrain.shape, part * len + i, dir) {
                    // The opposite direction
                    if terrain.flow[up] as usize == (dir + 3) % 8 + 1 {
                        *into |= 1 << (dir - 1);
                    }
                }
            }
        }
    });
    into
}

/// The cells of the gauges in the basin's block, by decreasing flow accumulation.
pub fn outlets(control: &Control, basin: &Block, terrain: &Terrain) -> Vec<u32> {
    let mut gauges = HashMap::new();
    for block in &control.blocks {
        if let Some(name) = block.name.strip_prefix("gauge ") {
            let place = |key: &str| match block.need(key).parse::<usize>() {
                Ok(place) => place,
                Err(_) => fail(&format!("[{}] has a bad {key}", block.name)),
            };
            let (x, y) = (place("cellx"), place("celly"));
            if x >= terrain.shape.cols || y >= terrain.shape.rows {
                fail(&format!("[{}] is outside the grid", block.name));
            }
            gauges.insert(name.to_string(), (y * terrain.shape.cols + x) as u32);
        }
    }
    let mut cells: Vec<u32> = basin
        .all("gauge")
        .map(|name| match gauges.get(&name.to_ascii_lowercase()) {
            Some(cell) => *cell,
            None => fail(&format!("there is no gauge {name}")),
        })
        .collect();
    cells.sort_by_key(|&cell| -(terrain.accum[cell as usize] as i64));
    cells
}

/// Walks upstream from each outlet.
pub fn walk(terrain: &Terrain, outlets: &[u32], threads: usize) -> Basin {
    let into = sources(terrain, threads);
    let most = terrain.flow.iter().filter(|&&dir| dir != 0).count();
    let mut walker = Walker {
        found: vec![false; terrain.flow.len()],
        stack: Vec::new(),
        basin: Basin {
            cells: Vec::with_capacity(most),
            down: Vec::with_capacity(most),
            child: Vec::with_capacity(most),
            children: Vec::with_capacity(most),
        },
    };
    for &outlet in outlets {
        let outlet = outlet as usize;
        if walker.found[outlet] {
            continue; // It is upstream of another
        }
        if terrain.flow[outlet] == 0 || terrain.accum[outlet] < 0.0 {
            fail("a gauge is in a cell with no data");
        }
        walker.add(outlet, NONE);
        while let Some(node) = walker.stack.pop() {
            let cell = walker.basin.cells[node as usize] as usize;
            walker.basin.child[node as usize] = walker.basin.cells.len() as u32;
            walker.basin.children[node as usize] = into[cell].count_ones() as u8;
            for dir in 1..=8 {
                if into[cell] >> (dir - 1) & 1 == 1 {
                    if let Some(up) = neighbour(&terrain.shape, cell, dir) {
                        walker.add(up, node);
                    }
                }
            }
        }
    }
    walker.basin
}

struct Walker {
    /// Whether each cell is in the basin already.
    found: Vec<bool>,
    /// The nodes whose sources aren't in it yet.
    stack: Vec<u32>,
    basin: Basin,
}

impl Walker {
    fn add(&mut self, cell: usize, down: u32) {
        if self.found[cell] {
            fail("the flow directions have a loop, or an outlet is upstream of one with less flow");
        }
        self.found[cell] = true;
        self.stack.push(self.basin.cells.len() as u32);
        self.basin.cells.push(cell as u32);
        self.basin.down.push(down);
        self.basin.child.push(0);
        self.basin.children.push(0);
    }
}
