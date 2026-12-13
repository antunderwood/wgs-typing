"""Compare which sites two or more C7 site tables call polymorphic.

Usage: python3 -I compare_tables.py MIN_MINOR TABLE.cassite...

Reads the sitetab binary format (magic, header, then id u64, presence u16 and
four allele counts u16 per site; little endian). A site is poly in a table
when at least MIN_MINOR panel profiles carry a non-majority allele (the same
test as the guided mask's MINMINOR), mono when present (>= 2 profiles) with
fewer, absent when the table does not hold it.
For each ordered pair of tables X, Y, over sites held by both: sites, poly in
X, poly in Y, poly in X but mono in Y, and the share of X's poly sites that Y
calls mono. Also sites poly in X that Y does not hold at all.
Requires numpy.
"""
import itertools, struct, sys
import numpy as np

DT = np.dtype([("id", "<u8"), ("presence", "<u2"), ("counts", "<u2", (4,))])


def load(path):
    b = open(path, "rb").read()
    assert b[:8] == b"CASTSTB1", path
    h = struct.unpack("<Q", b[8:16])[0]
    n = struct.unpack("<Q", b[16 + h:24 + h])[0]
    r = np.frombuffer(b, dtype=DT, count=n, offset=24 + h)
    minor = r["presence"] - r["counts"].max(axis=1)
    return r["id"], minor


def main(min_minor, *paths):
    m = int(min_minor)
    T = {p: load(p) for p in paths}
    print("x\ty\tshared_sites\tpoly_x\tpoly_y\tpoly_x_mono_y\tshare_of_poly_x_mono_in_y\tpoly_x_absent_y")
    for x, y in itertools.permutations(paths, 2):
        ix, mx = T[x]; iy, my = T[y]
        common, ax, ay = np.intersect1d(ix, iy, assume_unique=True, return_indices=True)
        px = mx[ax] >= m; py = my[ay] >= m
        absent = int(((mx >= m) & ~np.isin(ix, iy, assume_unique=True)).sum())
        pxmy = int((px & ~py).sum())
        print(f"{x}\t{y}\t{len(common)}\t{int(px.sum())}\t{int(py.sum())}\t{pxmy}\t{pxmy / max(1, int(px.sum())):.4f}\t{absent}")


if __name__ == "__main__":
    main(*sys.argv[1:])
