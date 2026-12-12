"""List the accessory runs of one pair, for inspection.

Usage: python3 -I runs_detail.py A.castp A.fna.gz B.castp [MIN_RUN]

Prints one row per run of at least MIN_RUN (default 100) sites of A whose
identifier is absent from B, in A's contig order: contig index, contig length,
first and last offset, sites, whether the run touches a contig end (within 100
bases), and the GC fraction of that stretch of A. Same rule as partdist.
"""
import gzip
import struct
import sys

import numpy as np


def read_castp(path):
    b = open(path, "rb").read()
    assert b[:8] == b"CASTPROF"
    vl = b[8]
    at = 9 + vl + 2
    n = struct.unpack_from("<Q", b, at)[0]
    at += 8
    x = np.frombuffer(b, dtype="<u8", count=n, offset=at)
    at += 8 * n + 8 + 8
    pos = np.frombuffer(b, dtype="<u4", count=2 * n, offset=at).reshape(n, 2)
    return x >> np.uint64(2), pos


def contigs(path):
    seqs, cur = [], []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cur or seqs:
                    seqs.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
    seqs.append("".join(cur))
    return seqs


def main(a, fa, b, min_run="100"):
    min_run = int(min_run)
    ia, pa = read_castp(a)
    ib, _ = read_castp(b)
    absent = ~np.isin(ia, ib, assume_unique=True)
    order = np.lexsort((pa[:, 1], pa[:, 0]))
    seqs = contigs(fa)
    print("contig\tcontig_len\tstart\tend\tsites\ttouches_end\tgc")
    run = []

    def close():
        if len(run) >= min_run:
            c = int(pa[run[0], 0])
            s, e = int(pa[run[0], 1]), int(pa[run[-1], 1])
            L = len(seqs[c])
            seg = seqs[c][s:e + 1].upper()
            gc = (seg.count("G") + seg.count("C")) / max(1, len(seg))
            print(f"{c}\t{L}\t{s}\t{e}\t{len(run)}\t{int(s < 100 or e > L - 100)}\t{gc:.3f}")
    prev = None
    for i in order:
        if prev is not None and pa[i, 0] != pa[prev, 0]:
            close()
            run = []
        if absent[i]:
            run.append(i)
        else:
            close()
            run = []
        prev = i
    close()


if __name__ == "__main__":
    main(*sys.argv[1:])
