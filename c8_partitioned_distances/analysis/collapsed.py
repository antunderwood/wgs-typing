"""How much of the profile accessory measure is collapsed repeats.

Usage: python3 collapsed.py A.castp B.castp B_ALL.cpl [MIN_RUN]

B_ALL.cpl: `partdist table-build` over B's whole assembly (every window, no
single-copy filter). Takes the sites of A absent from B's profile that lie in
runs of at least MIN_RUN (default 100) along A's contigs, the profile accessory
measure, and prints how many of them B's assembly carries in some copy number.
"""
import struct
import sys

import numpy as np

from runs_detail import read_castp


def read_table(path):
    b = open(path, "rb").read()
    assert b[:8] == b"CASTPLS1"
    hl = struct.unpack_from("<I", b, 8)[0]
    at = 12 + hl
    n = struct.unpack_from("<Q", b, at)[0]
    return np.frombuffer(b, dtype="<u8", count=n, offset=at + 8)


def main(a_path, b_path, table, min_run="100"):
    min_run = int(min_run)
    a, pa = read_castp(a_path)
    b, _ = read_castp(b_path)
    absent = ~np.isin(a, b)
    o = np.lexsort((pa[:, 1], pa[:, 0]))
    ab, c = absent[o], pa[o, 0]
    inrun = np.zeros(len(a), bool)
    i, n = 0, len(a)
    while i < n:
        if ab[i]:
            j = i
            while j < n and ab[j] and c[j] == c[i]:
                j += 1
            if j - i >= min_run:
                inrun[i:j] = True
            i = j
        else:
            i += 1
    ids = a[o][inrun]
    k = int(np.isin(ids, read_table(table)).sum())
    print(f"{len(ids)}\t{k}\t{k / len(ids) if len(ids) else float('nan'):.3f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
