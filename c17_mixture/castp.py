"""Read a CAST profile file (layout in antunderwood/cast src/io.rs, record 0010)."""
import struct

def read(path, positions=False):
    b = open(path, "rb").read()
    assert b[:8] == b"CASTPROF", path
    L = b[8]; o = 9 + L
    ver = b[9:o].decode(); k = b[o]; o += 2
    (S,) = struct.unpack_from("<Q", b, o); o += 8
    words = struct.unpack_from(f"<{S}Q", b, o); o += 8 * S
    prof = {w >> 2: w & 3 for w in words}
    if not positions:
        return ver, prof
    assert b[o:o + 8] == b"CASTPOS1"; o += 16
    pos = struct.unpack_from(f"<{2 * S}I", b, o)
    return ver, prof, [(w >> 2, w & 3, pos[2 * i], pos[2 * i + 1]) for i, w in enumerate(words)]

def write_like(src, dst, rows):
    """Write a profile file with src's header (spec version, k, input type) and the given
    (site, allele, contig, offset) rows, which must be ascending by site."""
    b = open(src, "rb").read()
    L = b[8]; head = b[:9 + L + 2]
    with open(dst, "wb") as fh:
        fh.write(head + struct.pack("<Q", len(rows)))
        fh.write(struct.pack(f"<{len(rows)}Q", *[(s << 2) | a for s, a, _, _ in rows]))
        fh.write(b"CASTPOS1" + struct.pack("<Q", len(rows)))
        fh.write(struct.pack(f"<{2 * len(rows)}I", *[x for _, _, c, o in rows for x in (c, o)]))
