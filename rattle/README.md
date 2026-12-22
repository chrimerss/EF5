# EF5's distributed model in Rattle

A port of EF5's CRESTPHYS water balance and kinematic wave routing, with the GeoTIFF input and output that
they need, to [Rattle](https://github.com/anthropics/rattle), a verified language that resembles Rust.

**Status:** the Rattle compiler has not compiled this code yet, because building it from source takes hours.
So far the sources have been checked by compiling them with `rustc`, with C's zlib in place of Rattle's.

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

A synthetic 1 km CONUS domain of 7000 x 3500 cells, 9,518,107 of them active, for 8 steps on 4 cores. All 21
output grids of the twin and of the port are bit for bit those of EF5 built with its default flags.

| Program, 4 threads | Seconds | Runs |
|---|---|---|
| EF5 before the I/O changes (`-O3 -march=native`) | 32.3 | 3 |
| EF5 with parallel and asynchronous I/O (`-O3 -march=native`) | 27.7 | 3 |
| C++ twin (`-O2`), `overlap` | 14.6 | 2 |
| Port compiled by `rustc`, `overlap` | 15.5 | 2 |
| Port compiled by Rattle | not measured yet | |

The two EF5 rows were timed against each other, and so were the twin and the port, but in different sessions.
The match in the port needs `powf(slope, 0.5)` not to become a square root. With that optimization, 6 of 9.5
million cells of one grid differ by 1 or 2 units in the last place. Rattle's own `powf` and `exp` round
differently from glibc's, so a few such differences are likely there too.
