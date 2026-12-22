//! EF5's distributed model with CRESTPHYS and the kinematic wave, on GeoTIFF grids.
//!
//! Usage: ef5 CONTROL [--threads N] [--io overlap|parallel|serial] [--level 0-10]

mod basin;
mod clock;
mod control;
mod pool;
mod setup;
mod tif;

use basin::Terrain;
use clock::Every;
use control::Control;
use kernel::sweep::{self, Net, Part};
use kernel::{Leak, State};
use setup::{Inputs, Model, locate};
use std::fs;
use std::time::Instant;
use tif::{Decode, Encode, Output, Shape, Tif};

/// For a cell with no node, or a node with none below it.
pub const NONE: u32 = sweep::NONE;

pub fn fail(why: &str) -> ! {
    eprintln!("ERROR: {why}");
    std::process::exit(1)
}

/// The kernel gives `None` if the nodes, leaks and forcings don't fit together, which `setup` rules out.
fn check(done: Option<()>) {
    if done.is_none() {
        fail("the network of nodes is damaged");
    }
}

/// How a step's input and output run.
#[derive(Clone, Copy, PartialEq)]
enum Io {
    /// On one thread, between the steps of the model.
    Serial,
    /// On all threads, between the steps of the model.
    Parallel,
    /// While the model runs: one thread waits for the disk, and all of them compress and decompress.
    Overlap,
}

struct Options {
    control: String,
    threads: usize,
    io: Io,
    level: u8,
}

fn options() -> Options {
    let mut args = std::env::args().skip(1);
    let usage = "usage: ef5 CONTROL [--threads N] [--io overlap|parallel|serial] [--level 0-10]";
    let Some(control) = args.next() else { fail(usage) };
    let cores = std::thread::available_parallelism().map_or(1, |cores| cores.get());
    let mut options = Options { control, threads: cores, io: Io::Overlap, level: 6 };
    while let Some(option) = args.next() {
        let Some(value) = args.next() else { fail(usage) };
        match (option.as_str(), value.as_str()) {
            ("--threads", n) => options.threads = n.parse().unwrap_or(1).clamp(1, 1024),
            ("--io", "overlap") => options.io = Io::Overlap,
            ("--io", "parallel") => options.io = Io::Parallel,
            ("--io", "serial") => options.io = Io::Serial,
            ("--level", n) => options.level = n.parse().unwrap_or(6).min(10),
            _ => fail(usage),
        }
    }
    options
}

struct Timer(Instant);

impl Timer {
    fn lap(&mut self, what: &str) {
        println!("{what:<28} {:.3} s", self.0.elapsed().as_secs_f64());
        self.0 = Instant::now();
    }
}

/// A grid that may be missing.
#[derive(Default)]
struct Forcing {
    name: String,
    tif: Tif,
    raster: Vec<f32>,
}

impl Forcing {
    /// Reads the file, but leaves the raster to be decoded. It is false if the file is missing.
    fn open(&mut self, name: String) -> bool {
        let file = fs::read(&name).ok();
        self.set(RawFile { name, bytes: file })
    }

    fn set(&mut self, file: RawFile) -> bool {
        self.name = file.name;
        match file.bytes {
            Some(bytes) => {
                self.tif = Tif::parse(&self.name, bytes);
                self.raster.resize(self.tif.cells(), 0.0);
                true
            }
            None => {
                self.raster.clear();
                false
            }
        }
    }
}

/// A file that was read ahead of time. It has no bytes if it is missing.
#[derive(Default)]
struct RawFile {
    name: String,
    bytes: Option<Vec<u8>>,
}

/// What the threads do during a step.
enum Task<'a> {
    Model(Part<'a>),
    Encode(Encode<'a>),
    Decode(Decode<'a>),
}

fn encode_all(outputs: &mut [Output], model: &Model, shape: &Shape, io_threads: usize, level: u8) {
    let mut tasks = Vec::new();
    for output in outputs.iter_mut() {
        tasks.extend(output.encode(shape, &model.node_at, level));
    }
    pool::run(io_threads, tasks, Encode::run);
    for output in outputs.iter() {
        output.write(shape);
    }
}

fn main() {
    let options = options();
    let threads = options.threads;
    let parts = threads * 8;
    let start = Instant::now();
    let mut timer = Timer(start);

    let control = Control::read(&options.control);
    let task = control.block("task", control.block("execute", "").need("task"));
    let basic = control.block("basic", "");
    let rain = control.block("precipforcing", task.need("precip"));
    let evap = control.block("petforcing", task.need("pet"));
    let supported = task.get("model").eq_ignore_ascii_case("crestphys")
        && task.get("routing").eq_ignore_ascii_case("kw")
        && basic.get("proj").eq_ignore_ascii_case("geographic");
    if !supported {
        fail("only CRESTPHYS with KW on a geographic grid is supported");
    }

    let mut names: Vec<String> = ["dem", "ddm", "fam"].iter().map(|key| basic.need(key).to_string()).collect();
    let parameters = setup::parameters(
        control.block("crestphysparamset", task.need("param_set")),
        control.block("kwparamset", task.need("routing_param_set")),
        &mut names,
    );
    let mut rasters = read_all(&names, threads);
    timer.lap("read the grids");

    let (shape, height) = std::mem::take(&mut rasters[0]);
    let (ddm, towards) = std::mem::take(&mut rasters[1]);
    let (fam, accum) = std::mem::take(&mut rasters[2]);
    if [ddm.cols, ddm.rows] != [shape.cols, shape.rows] || [fam.cols, fam.rows] != [shape.cols, shape.rows] {
        fail("the DEM, DDM and FAM differ in size");
    }
    let esri = basic.get("esriddm").eq_ignore_ascii_case("true") || basic.get("esriddm") == "1";
    let none = [shape.none, ddm.none, fam.none];
    let flow = basin::directions(&height, &towards, &accum, none, esri, threads);
    drop(towards);
    let terrain = Terrain { shape, height, accum, flow };
    let outlets = basin::outlets(&control, control.block("basin", task.need("basin")), &terrain);
    let basin = basin::walk(&terrain, &outlets, threads);
    if basin.cells.is_empty() {
        fail("the basin has no gauges");
    }
    timer.lap("find the basin");

    let every = Every::parse(task.need("timestep"));
    let hours = every.seconds() as f32 / 3600.0;
    let inputs = Inputs { terrain: &terrain, parameters: &parameters, rasters: &rasters, hours, threads };
    let mut model = setup::build(&inputs, &basin);
    drop(basin);
    drop(rasters);
    let shape = terrain.shape.clone();
    drop(terrain);
    let count = model.cells.len();
    timer.lap("set the nodes up");
    println!("{count} nodes, {} chunks, {} nodes across them", model.chunks.len(), model.trunk.len());

    let mut now = clock::parse(task.need("time_begin"));
    let end = clock::parse(task.need("time_end"));
    let (mut rain_time, mut pet_time) = (now, now);
    let (rain_every, pet_every) = (Every::parse(rain.need("freq")), Every::parse(evap.need("freq")));
    let (rain_convert, pet_convert) = (per_hour(rain.need("unit")), per_hour(evap.need("unit")));
    let rain_name = |time: i64| format!("{}/{}", rain.need("loc"), clock::dated(rain.need("name"), time));
    let out_dir = task.need("output");
    let grids = task.get("output_grids").to_ascii_lowercase();
    let (want_sm, want_q) = (grids.contains("soilmoisture"), grids.contains("unitstreamflow"));
    let state_dir = task.get("states");
    let state_time = if state_dir.is_empty() { None } else { Some(clock::parse(task.need("time_state"))) };

    // With `Overlap`, a step runs beside the I/O of others. The grid of precipitation for the next step is
    // decoded, and the file for the one after that is read. The outputs of the last step are encoded, and
    // those of the one before are written.
    let (mut rain_now, mut rain_next) = (Forcing::default(), Forcing::default());
    let mut rain_file = RawFile::default();
    let mut encoded: Vec<Output> = Vec::new();
    let mut pet_name = String::new();
    let mut pet = vec![0.0f32; count];
    let mut places = vec![NONE; count];
    let mut places_for: Option<(usize, usize, [f64; 3])> = None;
    let mut leaked = vec![Leak { lower: 0.0, upper: 0.0 }; count];
    let io_threads = if options.io == Io::Serial { 1 } else { threads };
    let mut pending: Vec<Output> = Vec::new();
    let (mut missing, mut steps, mut model_time) = (0, 0, 0.0);
    let loop_start = Instant::now();

    now = every.after(now);
    while now <= end {
        let step_start = Instant::now();
        if rain_time < now {
            rain_time = rain_every.after(rain_time);
        }
        if pet_time < now {
            pet_time = pet_every.after(pet_time);
        }
        let name = format!("{}/{}", evap.need("loc"), clock::dated(evap.need("name"), pet_time));
        if name != pet_name {
            pet_name = name.clone();
            let mut grid = Forcing::default();
            if grid.open(name) {
                pool::run(io_threads, grid.tif.decode(&mut grid.raster, parts), Decode::run);
            } else {
                println!("Missing PET file {pet_name}, assuming zeros");
            }
            let len = pool::part_len(count, parts);
            pool::run(threads, pet.chunks_mut(len).zip(model.cells.chunks(len)).collect(), |(pet, cells)| {
                for (pet, &cell) in pet.iter_mut().zip(cells) {
                    *pet = 0.0;
                    if !grid.raster.is_empty() {
                        let from = locate(&shape, &grid.tif.shape, cell as usize);
                        if from != NONE && grid.raster[from as usize] > 0.0 {
                            *pet = grid.raster[from as usize] * pet_convert;
                        }
                    }
                }
            });
        }

        let name = rain_name(rain_time);
        if rain_now.name != name {
            std::mem::swap(&mut rain_now, &mut rain_next);
            if rain_now.name != name || rain_now.raster.is_empty() {
                if rain_now.open(name) {
                    pool::run(io_threads, rain_now.tif.decode(&mut rain_now.raster, parts), Decode::run);
                } else {
                    println!("Missing precipitation file {}, assuming zeros", rain_now.name);
                    missing += 1;
                }
            }
        }
        // Where each node finds its rain changes only with the shape of the grid
        let from = &rain_now.tif.shape;
        let key = if rain_now.raster.is_empty() {
            None
        } else {
            Some((from.cols, from.rows, [from.cell, from.left, from.top]))
        };
        if key.is_none() || places_for != key {
            let there = key.is_some();
            let len = pool::part_len(count, parts);
            pool::run(threads, places.chunks_mut(len).zip(model.cells.chunks(len)).collect(), |(places, cells)| {
                for (place, &cell) in places.iter_mut().zip(cells) {
                    *place = if there { locate(&shape, from, cell as usize) } else { NONE };
                }
            });
            places_for = key;
        }

        // The model comes first, and I/O fills in behind it
        let model_start = Instant::now();
        let (mut sm, mut unit_q) = (vec![0.0f32; count], vec![0.0f32; count]);
        let overlap = options.io == Io::Overlap;
        let next = Some(rain_every.after(rain_time)).filter(|&time| overlap && time <= end);
        let mut ahead = false;
        if let Some(name) = next.map(&rain_name).filter(|name| *name != rain_next.name) {
            ahead = if rain_file.name == name {
                rain_next.set(std::mem::take(&mut rain_file))
            } else {
                rain_next.open(name)
            };
        }
        let later = next.map(|time| rain_every.after(time)).filter(|&time| time <= end).map(&rain_name);
        let net = Net {
            nodes: &model.nodes,
            leaks: &model.leaks,
            places: &places,
            pet: &pet,
            hours,
            precip: &rain_now.raster,
            precip_none: rain_now.tif.shape.none,
            precip_convert: rain_convert,
        };
        let mut tasks: Vec<Task<'_>> =
            split(&model.chunks, &mut model.state, &mut leaked, &mut sm, &mut unit_q);
        if overlap {
            for output in &mut pending {
                tasks.extend(output.encode(&shape, &model.node_at, options.level).into_iter().map(Task::Encode));
            }
        }
        if ahead {
            let decode = rain_next.tif.decode(&mut rain_next.raster, parts);
            tasks.extend(decode.into_iter().map(Task::Decode));
        }
        let work = |task: Task<'_>| match task {
            Task::Model(mut part) => check(sweep::chunk(&net, &mut part)),
            Task::Encode(encode) => encode.run(),
            Task::Decode(decode) => decode.run(),
        };
        if overlap {
            let done = std::mem::take(&mut encoded);
            let file = pool::run_beside(threads, tasks, work, || {
                done.iter().for_each(|output| output.write(&shape));
                later.map(|name| RawFile { bytes: fs::read(&name).ok(), name })
            });
            rain_file = file.unwrap_or_default();
        } else {
            pool::run(threads, tasks, work);
        }
        let mut whole =
            Part { first: 0, state: &mut model.state, leaked: &mut leaked, sm: &mut sm, unit_q: &mut unit_q };
        check(sweep::trunk(&net, &mut whole, &model.trunk));
        model_time += model_start.elapsed().as_secs_f64();
        encoded.append(&mut pending);

        let when = clock::dated("YYYYMMDD_HHUU", now);
        if state_time == Some(now) {
            let fields: [(&str, fn(&State) -> f32); 5] = [
                ("crestphys_SM", |state| state.sm),
                ("crestphys_GW", |state| state.gw),
                ("kwr_pCQ", |state| state.pq),
                ("kwr_pOQ", |state| state.po),
                ("kwr_IR", |state| state.ir),
            ];
            for (name, field) in fields {
                let values = model.state.iter().map(field).collect();
                pending.push(Output::new(format!("{state_dir}/{name}_{when}.tif"), values));
            }
        }
        if want_sm {
            pending.push(Output::new(format!("{out_dir}/sm.{when}.crestphys.tif"), sm));
        }
        if want_q {
            pending.push(Output::new(format!("{out_dir}/unitq.{when}.crestphys.tif"), unit_q));
        }
        if !overlap {
            encode_all(&mut pending, &model, &shape, io_threads, options.level);
            pending.clear();
        }
        steps += 1;
        println!("{when} {:.3} s", step_start.elapsed().as_secs_f64());
        now = every.after(now);
    }
    encoded.iter().for_each(|output| output.write(&shape));
    encode_all(&mut pending, &model, &shape, io_threads, options.level);
    println!("model regions {model_time:.3} s in {steps} steps");

    let run_time = loop_start.elapsed().as_secs_f64();
    let results = format!(
        "{{\n\"missingQPE\": {missing},\n\"missingQPF\": 0,\n\"runTimeSeconds\": {run_time:.6}\n}}"
    );
    if fs::write(&format!("{out_dir}/results.json"), results).is_err() {
        fail("can't write results.json");
    }
    println!("total {:.3} s", start.elapsed().as_secs_f64());
}

/// Reads and decodes grids, all at once.
fn read_all(names: &[String], threads: usize) -> Vec<(Shape, Vec<f32>)> {
    let mut tifs: Vec<Tif> = names.iter().map(|_| Tif::default()).collect();
    pool::run(threads, names.iter().zip(&mut tifs).collect(), |(name, tif)| match Tif::read(name) {
        Some(read) => *tif = read,
        None => fail(&format!("can't read {name}")),
    });
    let mut rasters: Vec<Vec<f32>> = tifs.iter().map(|tif| vec![0.0; tif.cells()]).collect();
    let mut tasks = Vec::new();
    for (tif, raster) in tifs.iter().zip(&mut rasters) {
        tasks.extend(tif.decode(raster, threads * 8));
    }
    pool::run(threads, tasks, Decode::run);
    tifs.into_iter().map(|tif| tif.shape).zip(rasters).collect()
}

/// What turns a rate such as `mm/6h` into one per hour.
fn per_hour(unit: &str) -> f32 {
    let time = match unit.split_once('/') {
        Some((_, time)) => time,
        None => unit,
    };
    (3600.0 / Every::parse(time).seconds() as f64) as f32
}

/// Gives each chunk its own part of what the model writes.
fn split<'a>(
    chunks: &[usize],
    mut state: &'a mut [State],
    mut leaked: &'a mut [Leak],
    mut sm: &'a mut [f32],
    mut unit_q: &'a mut [f32],
) -> Vec<Task<'a>> {
    let mut tasks = Vec::new();
    let mut first = 0;
    for &len in chunks {
        let (a, rest) = state.split_at_mut(len);
        state = rest;
        let (b, rest) = leaked.split_at_mut(len);
        leaked = rest;
        let (c, rest) = sm.split_at_mut(len);
        sm = rest;
        let (d, rest) = unit_q.split_at_mut(len);
        unit_q = rest;
        tasks.push(Task::Model(Part { first, state: a, leaked: b, sm: c, unit_q: d }));
        first += len;
    }
    tasks
}
