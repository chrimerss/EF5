# EF5's distributed model in Rattle

A port of EF5's CRESTPHYS water balance and kinematic wave routing, with the GeoTIFF input and output that
they need, to [Rattle](https://github.com/anthropics/rattle), a verified language that resembles Rust.

**Status:** `bazel build //ef5` proves the whole program, and the result is 1.3 times as fast as the same
algorithm in C++. "What is proved" says what that means, and what it doesn't.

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

The first build takes about 10 minutes on 4 cores, most of it for the proofs of Rattle's own library.

## What is proved

Rattle checks all of this on every build, without foreign code or extra axioms:

- **Memory safety.** The program has no undefined behaviour, for any input and any thread schedule.
- **No panics in the model.** `kernel/`, the water balance and the routing, never panics. An index
  that is out of bounds, which only a wrong setup could give, makes it return an error instead.
- **Water is conserved.** The contract of `balance` in `kernel/src/water.rt` says that if the stores, rates and
  three of the soil's parameters are finite, not negative and at most 2^40, and a step is between 4 ms and a
  century, then every store, flow and the evaporation is finite and not negative, and what is stored,
  evaporated and run off is what was stored and what rained, but for one part in 2^20 and 2^-20 mm. This is
  in exact arithmetic on the values of the floats, and assumes nothing about `powf`, `exp` and the other
  parameters.

`kernel/specs/Lib.antt` states the last one, and is what to read to judge it. `kernel/specs/Model.antt` is the
water balance as formulas. The proofs show that the code computes those, and that those conserve water. To check
the second part without Rattle's compiler, run `kernel/check-proofs.sh path/to/rattle/rattle`.

What is **not** proved:

- That the inputs are in those ranges. The program doesn't check it, and for a cell where they aren't, the
  theorem about water says nothing.
- That routing conserves water. It solves for the discharge to a tolerance of 1e-6, so it does only about that
  well.
- That the model is right, or that it equals EF5's. "Agreement with EF5" has a test of the latter.
- That `ef5/` never stops with an error, for example on a file that it can't read.

Rattle is new, and its [threat model](https://github.com/anthropics/rattle/blob/main/rattle/docs/THREAT_MODEL.md)
lists what has to be trusted and the holes that are known.

## Results

A synthetic 1 km CONUS domain of 7000 x 3500 cells, 9,518,107 of them active, for 8 steps on 4 cores.

| Program | 4 threads | 1 thread | Peak memory |
|---|---|---|---|
| EF5 before the I/O changes (`-O3 -march=native`) | 33.4 s | | 7.2 GB |
| EF5 with parallel and asynchronous I/O (same flags) | 30.2 s | | 7.6 GB |
| C++ twin (`-O3 -march=native -ffp-contract=off`) | 14.4 s | 47.3 s | 3.5 GB |
| Rattle, proved (`bazel build //ef5`) | **10.9 s** | **33.2 s** | 3.5 GB |

All of these are from one session, in which the programs took turns. With 4 threads, EF5's are means of two
runs, and the others of five (10.3 to 11.4 s for Rattle, 13.6 to 15.5 s for the twin). With one thread there was
one run each. The twin and the port use `--io overlap`.

- The new algorithm and memory layout give most of the gain. They visit the cells in post-order, with whole
  subbasins for each thread, where EF5 goes level by level through 4,082 levels.
- Rattle's lead over the twin is mostly compression: its zlib is faster than the system's (1.3), but its files
  are 1% larger. The model itself takes 3.5 s in Rattle and 4.1 s in C++. With `--level 0`, the whole run takes
  10.2 and 11.5 s (means of two).

The input and output modes, in seconds with 4 threads:

| `--io` | Rattle | C++ twin |
|---|---|---|
| `serial` | 19.7 | 30.6 |
| `parallel` | 11.6 | 14.6 |
| `overlap` | 10.9 | 14.4 |

So parallel I/O gives most of the gain here, and overlapping it with the model little more. On a slower disk the
overlap may matter more. (`serial` and `parallel` are means of two and four runs.)

### Agreement with EF5

EF5 here is built with its default flags. The twin's 21 output grids are bit for bit the same. So are those of
the port when `rustc` compiles it, which uses the C library's `powf` and `exp` as EF5 does. (That needs
`powf(slope, 0.5)` not to become a square root, or 6 cells of one grid differ in the last place.)

Rattle has its own `powf` and `exp`, which round to the nearest float where the C library sometimes doesn't.
So the program that Rattle compiles differs slightly from EF5. The proved build and one with `--unproved` give
the same grids bit for bit.

| Grid, after 8 steps | Cells that differ, of 9,518,107 | Largest difference |
|---|---|---|
| Unit streamflow, every step | 0 | 0 |
| Soil moisture, % | 55 | 7.6e-6 |
| Soil moisture and groundwater states, mm | 56 and 5 | 3.1e-5 |
| Interflow reservoir, mm | 12,298 | 1.1e-8 |
| Channel and overland discharge states | 12,622 and 2,721 | 2.3e-9 |

If `rustc` compiles the port with its `f32` functions rounded to the nearest, 19 of the 21 grids are those of
Rattle bit for bit. Only the two discharge states still differ.
