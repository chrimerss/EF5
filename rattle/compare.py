#!/usr/bin/env python3
"""Compares the Float32 GeoTIFFs of two runs, value by value.

Usage: compare.py REFERENCE_DIR OTHER_DIR [--rtol R] [--atol A]

Prints, for each grid, how many cells differ at all, the largest difference in
units in the last place (ulp), and the largest absolute difference. It fails if
a grid is missing, a no-data cell moves, or a value is outside the tolerance
|other - reference| <= atol + rtol * |reference|. Needs only NumPy.
"""
import argparse
import struct
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np


def read_tif(path):
    """Returns (raster, no-data value) of a strip-based Float32 TIFF."""
    data = Path(path).read_bytes()
    if data[:4] != b"II*\0":
        raise ValueError(f"{path} is not a little-endian TIFF")
    at = struct.unpack_from("<I", data, 4)[0]
    tags = {}
    for i in range(struct.unpack_from("<H", data, at)[0]):
        tag, kind, count = struct.unpack_from("<HHI", data, at + 2 + 12 * i)
        code, size = {2: ("s", 1), 3: ("H", 2), 4: ("I", 4), 12: ("d", 8)}[kind]
        where = at + 10 + 12 * i
        if count * size > 4:
            where = struct.unpack_from("<I", data, where)[0]
        tags[tag] = struct.unpack_from(f"<{count}{code}", data, where)
    cols, rows = tags[256][0], tags[257][0]
    strips = [
        data[o : o + n] if tags[259][0] == 1 else zlib.decompress(data[o : o + n])
        for o, n in zip(tags[273], tags[279])
    ]
    raster = np.frombuffer(b"".join(strips), "<f4").reshape(rows, cols)
    return raster, float(tags[42113][0].rstrip(b"\0")) if 42113 in tags else np.nan


def ordered(x):
    """Maps floats to integers so that neighbours differ by 1."""
    bits = x.view("<i4").astype(np.int64)
    return np.where(bits < 0, -(bits & 0x7FFFFFFF), bits)


def compare(name, reference, other, rtol, atol):
    if not (other / name).exists():
        return False, f"{name}: missing"
    a, none_a = read_tif(reference / name)
    b, none_b = read_tif(other / name)
    if a.shape != b.shape:
        return False, f"{name}: the shapes differ"
    valid = a != none_a
    if (valid != (b != none_b)).any():
        return False, f"{name}: the no-data cells differ"
    a, b = a[valid], b[valid]
    ulp = np.abs(ordered(a) - ordered(b))
    gap = np.abs(a.astype("f8") - b.astype("f8"))
    good = bool((gap <= atol + rtol * np.abs(a.astype("f8"))).all())
    return good, (
        f"{'ok  ' if good else 'FAIL'} {name}: {np.count_nonzero(ulp)} of {a.size}"
        f" cells differ, by up to {ulp.max()} ulp or {gap.max():.3g}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("reference", type=Path)
    parser.add_argument("other", type=Path)
    parser.add_argument("--rtol", type=float, default=0.0)
    parser.add_argument("--atol", type=float, default=0.0)
    args = parser.parse_args()
    names = sorted(p.name for p in args.reference.glob("*.tif"))
    if not names:
        sys.exit(f"{args.reference} has no grids")
    check = partial(
        compare,
        reference=args.reference,
        other=args.other,
        rtol=args.rtol,
        atol=args.atol,
    )
    with ProcessPoolExecutor(4) as pool:
        results = list(pool.map(check, names))
    for _, line in results:
        print(line)
    bad = sum(not good for good, _ in results)
    print(f"{len(results) - bad} of {len(results)} grids agree")
    sys.exit(bad > 0)


if __name__ == "__main__":
    main()
