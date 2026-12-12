//! Candidate C8: CAST distances partitioned into chromosomal and plasmid sites,
//! with pairwise accessory content. PROPOSED, not in force.
//!
//! Three parts:
//!
//! 1. A **plasmid site table**: the sorted set of CAST site identifiers (SPEC 2.2,
//!    flank pairs, middle base ignored) of every clean 31-base window in a frozen,
//!    named set of plasmid sequences. The table hash is the SHA-256 of the file.
//!    Input order does not change the file.
//! 2. **Contig classes**, per isolate: a contig of the isolate's own assembly is
//!    `plasmid` when at least `min_permille` / 1000 of its profile sites are in the
//!    table. This depends on the isolate and the table only, never on another
//!    isolate. A profile is then split into a chromosomal and a plasmid part.
//! 3. **Pairwise accessory content**: sites of A whose identifier is not in B,
//!    counted only in runs of at least `min_run` consecutive such sites along A's
//!    own contigs. A substitution removes at most 30 sites on each side and a
//!    contig break in B at most 30, so runs of 100 or more are sequence that B
//!    lacks. Depends on A and B only.
//!
//! The chromosomal distance is plain CAST `d` and `n` between the two chromosomal
//! parts, so a shared site counts as plasmid when either isolate has it on a
//! plasmid contig. Symmetric by construction.

use cast::{InputType, Profile};
use sha2::{Digest, Sha256};
use std::path::Path;

/// Window length. CAST default; profiles of another `k` are refused.
pub const K: usize = 31;
const MASK30: u64 = (1 << 30) - 1;
const MASK62: u64 = (1 << 62) - 1;

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Flank-pair key of a packed 31-mer: left 15 bases above the right 15 bases.
#[inline]
fn key(x: u64) -> u64 {
    ((x >> 32) << 30) | (x & MASK30)
}

/// Append the canonical site identifier (SPEC 2.2) of every window of `seq` whose
/// 31 bases are all A, C, G or T and that is not palindromic. No single-copy
/// filter: the table is a set, so copy number does not matter.
pub fn window_ids(seq: &[u8], out: &mut Vec<u64>) {
    let (mut fwd, mut rc, mut valid) = (0u64, 0u64, 0usize);
    for &b in seq {
        match code(b) {
            Some(c) => {
                fwd = ((fwd << 2) | c) & MASK62;
                rc = (rc >> 2) | ((3 - c) << 60);
                valid += 1;
                if valid >= K {
                    let (f, r) = (key(fwd), key(rc));
                    if f != r {
                        out.push(f.min(r));
                    }
                }
            }
            None => valid = 0,
        }
    }
}

/// Header of a plasmid site table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TableHeader {
    pub spec_version: String,
    pub k: u8,
    /// Version label, free text without tabs or newlines.
    pub label: String,
    /// Provenance, free text without tabs or newlines (source release and checksum).
    pub source: String,
    /// Number of sequences that went into the table.
    pub sequences: u64,
}

/// A frozen plasmid site table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlasmidTable {
    pub header: TableHeader,
    ids: Vec<u64>,
}

const TABLE_MAGIC: &[u8; 8] = b"CASTPLS1";

impl PlasmidTable {
    pub fn len(&self) -> usize {
        self.ids.len()
    }
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }
    pub fn contains(&self, id: u64) -> bool {
        self.ids.binary_search(&id).is_ok()
    }
    pub fn to_bytes(&self) -> Vec<u8> {
        let h = &self.header;
        let text = format!(
            "spec_version\t{}\nk\t{}\nlabel\t{}\nsource\t{}\nsequences\t{}\n",
            h.spec_version, h.k, h.label, h.source, h.sequences
        );
        let mut b = Vec::with_capacity(8 + 4 + text.len() + 8 + 8 * self.ids.len());
        b.extend_from_slice(TABLE_MAGIC);
        b.extend_from_slice(&(text.len() as u32).to_le_bytes());
        b.extend_from_slice(text.as_bytes());
        b.extend_from_slice(&(self.ids.len() as u64).to_le_bytes());
        for id in &self.ids {
            b.extend_from_slice(&id.to_le_bytes());
        }
        b
    }
    /// SHA-256 of the file, lowercase hex.
    pub fn hash(&self) -> String {
        hex(&Sha256::digest(self.to_bytes()))
    }
    pub fn from_bytes(b: &[u8]) -> anyhow::Result<Self> {
        anyhow::ensure!(b.len() >= 12 && &b[..8] == TABLE_MAGIC, "not a CASTPLS1 table");
        let hl = u32::from_le_bytes(b[8..12].try_into()?) as usize;
        anyhow::ensure!(b.len() >= 12 + hl + 8, "table is too short");
        let text = std::str::from_utf8(&b[12..12 + hl])?;
        let get = |k: &str| -> anyhow::Result<String> {
            text.lines()
                .find_map(|l| l.strip_prefix(k).and_then(|r| r.strip_prefix('\t')))
                .map(str::to_string)
                .ok_or_else(|| anyhow::anyhow!("table header has no {k}"))
        };
        let header = TableHeader {
            spec_version: get("spec_version")?,
            k: get("k")?.parse()?,
            label: get("label")?,
            source: get("source")?,
            sequences: get("sequences")?.parse()?,
        };
        let at = 12 + hl;
        let n = u64::from_le_bytes(b[at..at + 8].try_into()?) as usize;
        let body = &b[at + 8..];
        anyhow::ensure!(body.len() == 8 * n, "site count {n} does not fit the file size");
        let ids: Vec<u64> = body
            .chunks_exact(8)
            .map(|c| u64::from_le_bytes(c.try_into().unwrap()))
            .collect();
        anyhow::ensure!(ids.windows(2).all(|w| w[0] < w[1]), "table ids are not strictly ascending");
        Ok(Self { header, ids })
    }
    /// This table without the identifiers of `other` (for example a table built
    /// from complete chromosomes). The label is kept; the source records the
    /// other table's label and hash.
    pub fn subtract(&self, other: &PlasmidTable) -> anyhow::Result<Self> {
        anyhow::ensure!(
            self.header.spec_version == other.header.spec_version && self.header.k == other.header.k,
            "tables of different spec versions or k: refused"
        );
        let mut header = self.header.clone();
        header.source = format!("{}; minus {} {}", header.source, other.header.label, other.hash());
        let ids = self.ids.iter().copied().filter(|&x| !other.contains(x)).collect();
        Ok(Self { header, ids })
    }
    pub fn read(path: &Path) -> anyhow::Result<Self> {
        Self::from_bytes(&std::fs::read(path)?)
    }
}

/// Builds a table from sequences in any order. Memory: about 8 bytes per distinct
/// identifier, twice, plus one chunk.
pub struct TableBuilder {
    acc: Vec<u64>,
    chunk: Vec<u64>,
    cap: usize,
    sequences: u64,
}

impl TableBuilder {
    pub fn new(chunk_ids: usize) -> Self {
        Self { acc: Vec::new(), chunk: Vec::new(), cap: chunk_ids.max(1), sequences: 0 }
    }
    pub fn add(&mut self, seq: &[u8]) {
        self.sequences += 1;
        window_ids(seq, &mut self.chunk);
        if self.chunk.len() >= self.cap {
            self.flush();
        }
    }
    fn flush(&mut self) {
        self.chunk.sort_unstable();
        self.chunk.dedup();
        let (a, c) = (std::mem::take(&mut self.acc), std::mem::take(&mut self.chunk));
        let mut out = Vec::with_capacity(a.len() + c.len());
        let (mut i, mut j) = (0, 0);
        while i < a.len() || j < c.len() {
            let x = if j == c.len() || (i < a.len() && a[i] <= c[j]) {
                let x = a[i];
                i += 1;
                if j < c.len() && c[j] == x {
                    j += 1;
                }
                x
            } else {
                let x = c[j];
                j += 1;
                x
            };
            out.push(x);
        }
        drop(a);
        self.acc = out;
    }
    pub fn finish(mut self, label: &str, source: &str) -> PlasmidTable {
        self.flush();
        PlasmidTable {
            header: TableHeader {
                spec_version: cast::SPEC_VERSION.to_string(),
                k: K as u8,
                label: label.replace(['\t', '\n'], " "),
                source: source.replace(['\t', '\n'], " "),
                sequences: self.sequences,
            },
            ids: self.acc,
        }
    }
}

/// Class of one contig of one isolate, from its profile sites.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ContigClass {
    pub contig: u32,
    pub sites: u64,
    pub hits: u64,
    pub plasmid: bool,
}

/// Refuse a profile the table was not built for.
pub fn check(p: &Profile, t: &PlasmidTable) -> anyhow::Result<()> {
    anyhow::ensure!(
        p.spec_version() == t.header.spec_version && p.k() as usize == K && t.header.k as usize == K,
        "profile is {} k={}, table is {} k={}: refused",
        p.spec_version(),
        p.k(),
        t.header.spec_version,
        t.header.k
    );
    Ok(())
}

/// Contig classes of one profile: every contig holding at least one site, in
/// contig order. `plasmid` when `1000 * hits >= min_permille * sites`.
pub fn classify(p: &Profile, t: &PlasmidTable, min_permille: u64) -> anyhow::Result<Vec<ContigClass>> {
    check(p, t)?;
    let max = p.positions().iter().map(|q| q.contig).max().map_or(0, |m| m as usize + 1);
    let (mut sites, mut hits) = (vec![0u64; max], vec![0u64; max]);
    for (s, q) in p.sites().iter().zip(p.positions()) {
        sites[q.contig as usize] += 1;
        if t.contains(s.id) {
            hits[q.contig as usize] += 1;
        }
    }
    Ok((0..max)
        .filter(|&c| sites[c] > 0)
        .map(|c| ContigClass {
            contig: c as u32,
            sites: sites[c],
            hits: hits[c],
            plasmid: 1000 * hits[c] >= min_permille * sites[c],
        })
        .collect())
}

/// Profile file bytes (CAST record 0010 layout) for the sites of `p` that `keep`
/// selects. The result is read back with `cast::read_profile`, so CAST's own
/// checks, `d`, `n` and F1 filter apply to it unchanged.
pub fn subset_bytes(p: &Profile, keep: impl Fn(usize) -> bool) -> Vec<u8> {
    let idx: Vec<usize> = (0..p.sites().len()).filter(|&i| keep(i)).collect();
    let v = p.spec_version().as_bytes();
    let mut b = Vec::with_capacity(32 + 16 * idx.len());
    b.extend_from_slice(b"CASTPROF");
    b.push(v.len() as u8);
    b.extend_from_slice(v);
    b.push(p.k());
    b.push(match p.input_type() {
        InputType::Assembly => 0,
        InputType::Reads => 1,
    });
    b.extend_from_slice(&(idx.len() as u64).to_le_bytes());
    for &i in &idx {
        let s = p.sites()[i];
        let c = match s.allele {
            b'A' => 0u64,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        };
        b.extend_from_slice(&((s.id << 2) | c).to_le_bytes());
    }
    b.extend_from_slice(b"CASTPOS1");
    b.extend_from_slice(&(idx.len() as u64).to_le_bytes());
    for &i in &idx {
        let q = p.positions()[i];
        b.extend_from_slice(&q.contig.to_le_bytes());
        b.extend_from_slice(&q.offset.to_le_bytes());
    }
    b
}

/// Split a profile by contig class: (chromosomal part, plasmid part) as file bytes.
pub fn split(p: &Profile, classes: &[ContigClass]) -> (Vec<u8>, Vec<u8>) {
    let max = classes.iter().map(|c| c.contig as usize + 1).max().unwrap_or(0);
    let mut pl = vec![false; max];
    for c in classes {
        pl[c.contig as usize] = c.plasmid;
    }
    let is_pl = |i: usize| pl.get(p.positions()[i].contig as usize).copied().unwrap_or(false);
    (subset_bytes(p, |i| !is_pl(i)), subset_bytes(p, is_pl))
}

/// Sites of A absent from B, in runs of at least `min_run` along A's contigs.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Accessory {
    /// All sites of A whose identifier is not in B.
    pub a_only_sites: u64,
    /// Of those, sites in runs of at least `min_run`, on A's chromosomal contigs.
    pub chrom_run_sites: u64,
    /// The same on A's plasmid contigs.
    pub plasmid_run_sites: u64,
    /// Number of such runs.
    pub runs: u64,
}

/// Accessory content of A relative to B. `a_plasmid[c]` is true when A's contig
/// `c` is a plasmid contig (contigs past the end count as chromosomal).
pub fn accessory(a: &Profile, b: &Profile, a_plasmid: &[bool], min_run: u64) -> Accessory {
    let ids: Vec<u64> = b.sites().iter().map(|s| s.id).collect();
    accessory_vs(a, &ids, a_plasmid, min_run)
}

/// All canonical window identifiers of a sequence set, sorted and deduplicated,
/// with no single-copy filter: the "any copy" presence set of an assembly.
pub fn all_ids<'a>(seqs: impl IntoIterator<Item = &'a [u8]>) -> Vec<u64> {
    let mut v = Vec::new();
    for s in seqs {
        window_ids(s, &mut v);
    }
    v.sort_unstable();
    v.dedup();
    v
}

/// As `accessory`, but a site of A counts as absent only if its identifier is
/// not in `b_ids` (sorted). With `b_ids` from `all_ids` of B's assembly, a site
/// that B carries in several copies (and so drops from its profile) is present.
pub fn accessory_vs(a: &Profile, b_ids: &[u64], a_plasmid: &[bool], min_run: u64) -> Accessory {
    let sa = a.sites();
    let mut absent = vec![false; sa.len()];
    let mut j = 0;
    for (i, s) in sa.iter().enumerate() {
        while j < b_ids.len() && b_ids[j] < s.id {
            j += 1;
        }
        absent[i] = !(j < b_ids.len() && b_ids[j] == s.id);
    }
    let pa = a.positions();
    let mut order: Vec<usize> = (0..sa.len()).collect();
    order.sort_unstable_by_key(|&i| ((pa[i].contig as u64) << 32) | pa[i].offset as u64);
    let mut acc = Accessory { a_only_sites: absent.iter().filter(|&&x| x).count() as u64, ..Default::default() };
    let close = |contig: u32, len: u64, acc: &mut Accessory| {
        if len >= min_run {
            acc.runs += 1;
            if a_plasmid.get(contig as usize).copied().unwrap_or(false) {
                acc.plasmid_run_sites += len;
            } else {
                acc.chrom_run_sites += len;
            }
        }
    };
    let (mut run, mut cur) = (0u64, u32::MAX);
    for &i in &order {
        let c = pa[i].contig;
        if c != cur {
            close(cur, run, &mut acc);
            run = 0;
            cur = c;
        }
        if absent[i] {
            run += 1;
        } else {
            close(c, run, &mut acc);
            run = 0;
        }
    }
    close(cur, run, &mut acc);
    acc
}

/// Per-contig plasmid flags from classes, indexed by contig.
pub fn plasmid_flags(classes: &[ContigClass]) -> Vec<bool> {
    let max = classes.iter().map(|c| c.contig as usize + 1).max().unwrap_or(0);
    let mut v = vec![false; max];
    for c in classes {
        v[c.contig as usize] = c.plasmid;
    }
    v
}

pub fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|x| format!("{x:02x}")).collect()
}
