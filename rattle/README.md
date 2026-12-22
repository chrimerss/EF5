# EF5's distributed model in Rattle

A port of EF5's CRESTPHYS water balance and kinematic wave routing, with the GeoTIFF input and output that
they need, to [Rattle](https://github.com/anthropics/rattle), a verified language that resembles Rust.

**Status:** the program runs, and is faster than the same algorithm in C++. It was built with `--unproved`, so
for now nothing is guaranteed of it. The proofs are under way.

| Folder | What it has |
|---|---|
| `kernel/` | One cell's water balance and routing, the sweep over all cells, and the proof about water |
| `pack/` | zlib streams for the TIF files |
| `ef5/` | The program: control file, setup, threads, GeoTIFF, and the time loop |
| `twin/` | The same algorithm in C++, to compare languages rather than algorithms |
| `compare.py` | Compares two output folders cell by cell |

## Running it

Build Rattle's compiler as its README says, set `path` in `MODULE.bazel` to its folder, and then:

```sh
bazel build //ef5                                                    # with proofs
bazel-bin/ef5/ef5 control.txt --threads 4 --io overlap --level 6     # the options are optional
g++ -O2 -std=gnu++11 -o ef5_twin twin/twin.cpp -pthread -lz          # the C++ twin, with the same options
python3 compare.py REFERENCE_FOLDER OTHER_FOLDER
```

`--io serial` reads and writes on one thread between steps, `parallel` does so on all threads, and `overlap`
also runs it beside the model, with one more thread that waits for the disk.

It supports one parameter set, the default gauge, TIF grids and geographic projections. It has no snow,
inundation, data assimilation or time series, and **it doesn't read initial state files**.

## What is proved

`kernel/specs/Lib.antt` states it. If the stores, rates and three of the soil's parameters are finite, not
negative and at most 2^40, and a step is between 4 ms and a century, then after `balance`

- every store, flow and the evaporation is finite and not negative, and
- what is stored, evaporated and run off is what was stored and what rained, but for one part in 2^20 and
  2^-20 mm, in exact arithmetic on the values of the floats.

It assumes nothing about `powf`, `exp` and the other parameters. To check it without Rattle's compiler:

```sh
kernel/check-proofs.sh path/to/rattle/rattle
```

What is **not** established yet:

- The proof is about a model of `water.rt` that was written by hand. Rattle has to prove the contract on
  `balance`, which connects the two, and that proof isn't written.
- That the kernel never panics is declared (`#![never_panics]`), and Rattle has yet to check it.
- Nothing is proved about routing. It solves for the discharge to a tolerance of 1e-6, so it conserves water
  only about that well.

## Results

A synthetic 1 km CONUS domain of 7000 x 3500 cells, 9,518,107 of them active, for 8 steps on 4 cores.

| Program | 4 threads | 1 thread | Peak memory |
|---|---|---|---|
| EF5 before the I/O changes (`-O3 -march=native`) | 34.4 s | | 7.3 GB |
| EF5 with parallel and asynchronous I/O (same flags) | 29.6 s | | 7.6 GB |
| C++ twin (`-O3 -march=native -ffp-contract=off`) | 14.8 s | 50.3 s | 3.5 GB |
| Rattle (`-O3 --whole-program`) | **11.3 s** | **36.0 s** | 3.5 GB |

With 4 threads, these are means of two runs, which took turns in one session and differ by 5% at most. With
one thread there was one run each. The twin and the port use `--io overlap`.

- The new algorithm and memory layout give most of the gain. They visit the cells in post-order, with whole
  subbasins for each thread, where EF5 goes level by level through 4,082 levels.
- Of the 3.5 s between the twin and Rattle, about 0.5 s is in the model, which takes 3.5 s of Rattle's time and
  4.0 s of the twin's. Most of the rest is compression: Rattle's zlib is faster than the system's (1.3), but
  its files are 1% larger. With `--level 0`, the two take 9.4 and 10.6 s (one run each).
- `overlap` hardly beats `parallel` here: 11.3 and 11.5 s in Rattle, and 14.8 and 14.6 s in C++. On a slower
  disk it may matter more. `serial` took 30.4 s in an earlier version of the twin, when `parallel` took 15.3 s.

### Agreement with EF5

EF5 here is built with its default flags. The twin's 21 output grids are bit for bit the same. So are those of
the port when `rustc` compiles it, which uses the C library's `powf` and `exp` as EF5 does. (That needs
`powf(slope, 0.5)` not to become a square root, or 6 cells of one grid differ in the last place.)

Rattle has its own `powf` and `exp`, which round to the nearest float where the C library sometimes doesn't.
So the program that Rattle compiles differs slightly from EF5:

| Grid, after 8 steps | Cells that differ, of 9,518,107 | Largest difference |
|---|---|---|
| Unit streamflow, every step | 0 | 0 |
| Soil moisture, % | 55 | 7.6e-6 |
| Soil moisture and groundwater states, mm | 56 and 5 | 3.1e-5 |
| Interflow reservoir, mm | 12,298 | 1.1e-8 |
| Channel and overland discharge states | 12,622 and 2,721 | 2.3e-9 |

If `rustc` compiles the port with its `f32` functions rounded to the nearest, 19 of the 21 grids are those of
Rattle bit for bit. Only the two discharge states still differ.
