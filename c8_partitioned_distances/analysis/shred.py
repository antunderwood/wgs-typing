"""Cut a complete genome into pieces and record which replicon class each came from.

Usage: python3 shred.py GENOME.fna.gz PIECE_BP OUT.fna OUT.truth.tsv

A record whose header contains "plasmid" (case ignored) is a plasmid; every other
record is chromosomal. PIECE_BP 0 keeps records whole. Pieces are consecutive and
non-overlapping; the last piece of a record may be shorter. OUT.truth.tsv has
one row per output contig in order: contig index (from 0), class, length.
"""
import gzip
import sys


def records(path):
    name, seq = None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def main(path, piece, out, truth):
    piece = int(piece)
    i = 0
    with open(out, "w") as w, open(truth, "w") as t:
        t.write("contig\tclass\tlength\n")
        for name, seq in records(path):
            cls = "plasmid" if "plasmid" in name.lower() else "chromosome"
            step = piece if piece > 0 else len(seq)
            for s in range(0, len(seq), step):
                part = seq[s:s + step]
                w.write(f">c{i}\n{part}\n")
                t.write(f"{i}\t{cls}\t{len(part)}\n")
                i += 1


if __name__ == "__main__":
    main(*sys.argv[1:])
