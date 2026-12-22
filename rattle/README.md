# EF5's distributed model in Rattle

A port of EF5's CRESTPHYS water balance and kinematic wave routing, with the GeoTIFF input and output that
they need, to [Rattle](https://github.com/anthropics/rattle), a verified language that resembles Rust.

**Status:** Rattle's first bootstrap compiler, which has no optimizer and no prover, compiles this code, and the
program's output is right (see Results). The optimized build and the proofs wait for the full compiler.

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

| Program, 4 threads | Seconds | Runs |
|---|---|---|
| EF5 before the I/O changes (`-O3 -march=native`) | 32.3 | 3 |
| EF5 with parallel and asynchronous I/O (`-O3 -march=native`) | 27.7 | 3 |
| C++ twin (`-O2`), `overlap` | 14.6 | 2 |
| Port compiled by `rustc`, `overlap` | 15.5 | 2 |
| Port compiled by Rattle | not measured yet | |

The two EF5 rows were timed against each other, and so were the twin and the port, but in different sessions.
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
| Channel and overland discharge states | 1,305 and 1,080 | 1.6e-9 |

These are from the port compiled by `rustc` with its `f32` functions rounded to the nearest. The program from
Rattle's bootstrap compiler gave the same bits in all 14 grids of the 7 steps that it was given time for.
