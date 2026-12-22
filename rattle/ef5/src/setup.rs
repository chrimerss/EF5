//! Turns the grids into the nodes that the kernel runs.

use crate::basin::{Basin, Terrain};
use crate::control::Block;
use crate::tif::Shape;
use crate::{NONE, pool};
use kernel::{Node, Soil, State};

/// A parameter: a number, and perhaps a grid to multiply it with.
pub struct Parameter {
    pub scalar: f32,
    pub grid: Option<usize>,
}

/// The parameters of CRESTPHYS, and then those of the kinematic wave.
pub const NAMES: [&str; 18] = [
    "wm", "b", "im", "ke", "fc", "ksoil", "iwu", "igw", "hmaxaq", "gwc", "gwe", //
    "under", "leaki", "th", "isu", "alpha", "beta", "alpha0",
];
pub const CREST_COUNT: usize = 11;

/// Reads the parameters, and adds the names of their grids to `grids`.
pub fn parameters(crest: &Block, wave: &Block, grids: &mut Vec<String>) -> Vec<Parameter> {
    let mut all = Vec::new();
    for (i, name) in NAMES.iter().enumerate() {
        let block = if i < CREST_COUNT { crest } else { wave };
        let grid = block.get(&format!("{name}_grid"));
        let mut parameter = Parameter { scalar: block.number(name), grid: None };
        if !grid.is_empty() {
            parameter.grid = Some(grids.len());
            grids.push(grid.to_string());
        }
        all.push(parameter);
    }
    all
}

pub struct Model {
    /// The last one only ends the leaks of the one before.
    pub nodes: Vec<Node>,
    pub cells: Vec<u32>,
    pub leaks: Vec<u32>,
    pub state: Vec<State>,
    /// The node of each cell of the grid.
    pub node_at: Vec<u32>,
    /// The lengths of the runs of nodes that threads can do on their own.
    pub chunks: Vec<usize>,
    /// The nodes with some upstream node in another chunk.
    pub trunk: Vec<u32>,
}

/// Where the numbers of EF5's nodes went, and back.
struct Order {
    post: Vec<u32>,
    old: Vec<u32>,
    size: Vec<u32>,
}

/// Post-order, where the nodes that drain into one keep their order.
fn post_order(basin: &Basin) -> Order {
    let count = basin.cells.len();
    let mut order = Order { post: vec![0; count], old: vec![0; count], size: vec![1; count] };
    for i in (0..count).rev() {
        if basin.down[i] != NONE {
            order.size[basin.down[i] as usize] += order.size[i];
        }
    }
    let mut done = 0;
    for i in 0..count {
        if basin.down[i] == NONE {
            done += order.size[i];
            order.post[i] = done - 1;
        }
        let mut last = order.post[i];
        let first = basin.child[i] as usize;
        for child in (first..first + basin.children[i] as usize).rev() {
            order.post[child] = last - 1;
            last -= order.size[child];
        }
        order.old[order.post[i] as usize] = i as u32;
    }
    order
}

/// The reference point of a cell, in EF5's mix of precisions.
fn place(shape: &Shape, cell: usize) -> (f32, f32) {
    let (x, y) = (cell % shape.cols, cell / shape.cols);
    let east = x as f32 as f64 * shape.cell + shape.left;
    let north = shape.top - y as f32 as f64 * shape.cell;
    (east as f32, north as f32)
}

/// The cell of `to` where the cell of `from` lies, or `NONE`.
pub fn locate(from: &Shape, to: &Shape, cell: usize) -> u32 {
    if from.cols == to.cols && from.rows == to.rows {
        return cell as u32;
    }
    let (x, y) = place(from, cell);
    let (east, north) = (x as f64, y as f64);
    if to.left > east || to.right < east || to.bottom > north || to.top < north {
        return NONE;
    }
    let x = (((east - to.left) as f32) as f64 / to.cell) as f32;
    let y = (((to.top - north) as f32) as f64 / to.cell) as f32;
    let x = (x as usize).min(to.cols - 1);
    let y = (y as usize).min(to.rows - 1);
    (y * to.cols + x) as u32
}

/// Sizes of cells on a sphere. `metres` is their length from north to south.
struct Earth {
    metres: f64,
}

impl Earth {
    fn east(&self, latitude: f32) -> f64 {
        self.metres * ((latitude / 180.0) as f64 * 3.1415926).cos()
    }

    fn length(&self, latitude: f32, dir: u8) -> f32 {
        if dir == 3 || dir == 7 {
            return self.metres as f32;
        }
        let east = self.east(latitude);
        if dir % 2 == 1 {
            return east as f32;
        }
        (east * east + self.metres * self.metres).sqrt() as f32
    }

    /// In km2.
    fn area(&self, latitude: f32) -> f32 {
        let east = self.east(latitude) as f32;
        (east as f64 * self.metres / 1000000.0) as f32
    }
}

pub struct Inputs<'a> {
    pub terrain: &'a Terrain,
    pub parameters: &'a [Parameter],
    pub rasters: &'a [(Shape, Vec<f32>)],
    pub hours: f32,
    pub threads: usize,
}

/// Negative, or else at most 1. A NaN stays.
fn fraction(x: f32) -> f32 {
    if x < 0.0 {
        0.0
    } else if x > 1.0 {
        1.0
    } else {
        x
    }
}

fn or_if_negative(x: f32, default: f32) -> f32 {
    if x < 0.0 { default } else { x }
}

/// A node, its state at the start, and how many seconds interflow takes to cross it.
fn node(inputs: &Inputs<'_>, basin: &Basin, order: &Order, i: usize) -> (Node, State, f32) {
    let terrain = inputs.terrain;
    let old = order.old[i] as usize;
    let cell = basin.cells[old] as usize;
    let height = |cell: usize| terrain.height[cell] as i64;

    let earth = Earth { metres: (terrain.shape.cell as f32 * 110574.0) as f64 };
    let latitude = place(&terrain.shape, cell).1;
    let dir = terrain.flow[cell];
    let mut hor_len = earth.length(latitude, dir);
    let mut rise = 1.0;
    if basin.down[old] != NONE {
        let below = basin.cells[basin.down[old] as usize] as usize;
        rise = (height(cell) - height(below)) as f32;
    } else {
        match terrain.next(cell) {
            Some(below) if terrain.flow[below] != 0 => {
                rise = terrain.height[cell] - height(below) as f32;
            }
            _ => hor_len = earth.length(latitude, 3),
        }
    }
    let slope = (if (rise as f64) < 1.0 { 1.0 } else { rise as f64 } / hor_len as f64) as f32;
    let area = earth.area(latitude);

    let mut v = [0.0f32; NAMES.len()];
    for (k, parameter) in inputs.parameters.iter().enumerate() {
        v[k] = parameter.scalar;
        if let Some(grid) = parameter.grid {
            let (shape, raster) = &inputs.rasters[grid];
            let from = locate(&terrain.shape, shape, cell);
            if from != NONE {
                let scale = raster[from as usize];
                v[k] *= if scale == 0.0 { 0.01 } else { scale };
            }
        } else if k == 2 {
            v[k] = (v[k] as f64 / 100.0) as f32;
        }
    }
    let given = |k: usize| inputs.parameters[k].grid.is_none();
    let [wm, b, im, ke, fc, ksoil, iwu, igw, hmaxaq, gwc, gwe, under, leaki, th, isu, alpha, beta, alpha0] = v;
    let mut state = State { sm: 0.0, gw: 0.0, pq: 0.0, po: 0.0, ir: 0.0 };
    if given(6) {
        state.sm = ((iwu * wm) as f64 / 100.0) as f32;
    }
    if given(7) {
        state.gw = ((igw * hmaxaq) as f64 / 100.0) as f32;
    }
    if given(14) {
        state.ir = isu;
    }
    if state.sm < 0.0 {
        state.sm = 0.0;
    }

    let wm = or_if_negative(wm, 100.0);
    let b = if b.is_nan() { 0.0 } else { or_if_negative(b, 1.0) };
    let ksoil = fraction(ksoil);
    let soil = Soil {
        wm,
        wm_max: wm * (1.0 + b),
        b_plus: 1.0 + b,
        b_inverse: 1.0 / (1.0 + b),
        pervious: 1.0 - fraction(im),
        ke,
        fc: or_if_negative(fc, 1.0),
        hmaxaq: or_if_negative(hmaxaq, 0.1),
        gwc: or_if_negative(gwc, 0.0),
        gwe: or_if_negative(gwe, 0.0),
    };
    let speed = (under as f64 * slope.powf(0.5) as f64) as f32;
    let node = Node {
        drain: 1.0 - (1.0 - ksoil as f64).powf(inputs.hours as f64),
        flow_width: area as f64 * 1000000.0 / hor_len as f64,
        soil,
        alpha: or_if_negative(alpha, 1.0),
        beta: or_if_negative(beta, 0.6),
        alpha0: or_if_negative(alpha0, 1.0),
        leaki: fraction(leaki),
        hor_len,
        area,
        contrib_area: area,
        split: 1.0,
        area_lower: 0.0,
        area_upper: 0.0,
        size: order.size[old],
        leak_start: 0,
        channel: (terrain.accum[cell] as i64) as f32 > th,
    };
    (node, state, hor_len / speed)
}

/// The nodes that a hillslope node's interflow leaks into, and the share of the lower one.
#[derive(Clone, Copy)]
struct Target {
    lower: u32,
    upper: u32,
    split: f32,
}

/// Follows the interflow of a node for one time step.
fn follow(nodes: &[Node], down: &[u32], crossing: &[f32], from: usize, seconds: f32) -> Target {
    let mut target = Target { lower: NONE, upper: NONE, split: 1.0 };
    if nodes[from].channel {
        return target;
    }
    let (mut before, mut time) = (0.0f32, 0.0f32);
    let mut at = from as u32;
    while time < seconds && at != NONE && !nodes[at as usize].channel {
        before = time;
        target.upper = at;
        time = (time as f64 + crossing[at as usize] as f64) as f32;
        at = down[at as usize];
    }
    target.lower = at;
    if at != NONE && !nodes[at as usize].channel {
        target.split = (seconds - before) / (time - before);
    }
    target
}

pub fn build(inputs: &Inputs<'_>, basin: &Basin) -> Model {
    let threads = inputs.threads;
    let count = basin.cells.len();
    let order = post_order(basin);
    let blank = node(inputs, basin, &order, 0).0;

    let mut nodes = vec![blank; count + 1];
    let mut state = vec![State { sm: 0.0, gw: 0.0, pq: 0.0, po: 0.0, ir: 0.0 }; count];
    let mut crossing = vec![0.0f32; count];
    let len = pool::part_len(count, threads * 8);
    let parts = nodes[..count]
        .chunks_mut(len)
        .zip(state.chunks_mut(len))
        .zip(crossing.chunks_mut(len))
        .enumerate()
        .collect();
    pool::run(threads, parts, |(part, ((nodes, state), crossing))| {
        for i in 0..nodes.len() {
            (nodes[i], state[i], crossing[i]) = node(inputs, basin, &order, part * len + i);
        }
    });

    let mut cells = vec![0; count];
    let mut down = vec![NONE; count];
    let mut node_at = vec![NONE; inputs.terrain.flow.len()];
    for i in 0..count {
        let old = order.old[i] as usize;
        cells[i] = basin.cells[old];
        node_at[cells[i] as usize] = i as u32;
        if basin.down[old] != NONE {
            down[i] = order.post[basin.down[old] as usize];
        }
    }
    for i in 0..count {
        let mut area = nodes[i].area;
        let (mut at, mut left) = (i, nodes[i].size as usize - 1);
        while left > 0 {
            area += nodes[at - 1].contrib_area;
            let size = nodes[at - 1].size as usize;
            left -= size;
            at -= size;
        }
        nodes[i].contrib_area = area;
    }

    let mut targets = vec![Target { lower: NONE, upper: NONE, split: 1.0 }; count];
    let seconds = inputs.hours * 3600.0;
    pool::run(threads, targets.chunks_mut(len).enumerate().collect(), |(part, targets)| {
        for (i, target) in targets.iter_mut().enumerate() {
            *target = follow(&nodes, &down, &crossing, part * len + i, seconds);
        }
    });
    let leaks = connect(&mut nodes, &targets, &order);
    let chunks = cut(&nodes, count, if threads == 1 { 1 } else { threads * 16 });
    let mut trunk = Vec::new();
    let mut start = 0;
    for &chunk in &chunks {
        for i in 0..chunk {
            if nodes[start + i].size as usize > i + 1 {
                trunk.push((start + i) as u32);
            }
        }
        start += chunk;
    }
    Model { nodes, cells, leaks, state, node_at, chunks, trunk }
}

/// Lists the sources of the leaks into each node, in the order in which EF5 adds them.
fn connect(nodes: &mut [Node], targets: &[Target], order: &Order) -> Vec<u32> {
    let mut fill = vec![0u32; nodes.len()];
    for target in targets {
        for to in [target.lower, target.upper] {
            if to != NONE {
                fill[to as usize] += 1;
            }
        }
    }
    let mut total = 0;
    for (node, fill) in nodes.iter_mut().zip(&mut fill) {
        node.leak_start = total;
        total += *fill;
        *fill = node.leak_start;
    }
    let mut leaks = vec![0; total as usize];
    for &i in order.post.iter().rev() {
        let target = targets[i as usize];
        for (to, leak) in [(target.lower, 2 * i), (target.upper, 2 * i + 1)] {
            if to != NONE {
                leaks[fill[to as usize] as usize] = leak;
                fill[to as usize] += 1;
            }
        }
    }
    for (i, target) in targets.iter().enumerate() {
        nodes[i].split = target.split;
        if target.lower != NONE {
            nodes[i].area_lower = nodes[target.lower as usize].area;
        }
        if target.upper != NONE {
            nodes[i].area_upper = nodes[target.upper as usize].area;
        }
    }
    leaks
}

/// Cuts the nodes into about `parts` chunks, near places where few subtrees are cut in two.
fn cut(nodes: &[Node], count: usize, parts: usize) -> Vec<usize> {
    let mut open = vec![0i32; count + 2];
    for i in 0..count {
        open[i + 2 - nodes[i].size as usize] += 1;
        open[i + 1] -= 1;
    }
    let mut now = 0;
    for open in &mut open {
        now += *open;
        *open = now;
    }
    let mut chunks = Vec::new();
    let mut last = 0;
    for c in 1..parts {
        let (middle, reach) = (count * c / parts, count / parts / 4);
        let mut best = middle;
        for at in middle - reach..middle + reach {
            if open[at] < open[best] {
                best = at;
            }
        }
        if best > last {
            chunks.push(best - last);
            last = best;
        }
    }
    chunks.push(count - last);
    chunks
}
