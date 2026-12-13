//! Candidate C19, sub-candidate A: a two-tier per-base mask for CAST profiles.
//!
//! CAST SPEC 2.3 discards every 31-base window that holds a masked base, so one
//! masked base removes up to 31 sites. C19 keeps the strict SPEC 7.2 mask for the
//! middle base (the allele) and applies a permissive mask to the 30 flank bases
//! (the identifier). A doubtful flank base can give a site a wrong name; it cannot
//! change the allele read at a correctly named site.
//!
//! Every base has a tier (written by `scripts/mask_tiers.py` from the isolate's own
//! reads): 0 passes the SPEC 7.2 agreement mask, 1 fails it but at least half of
//! the reads carry the assembly base, 2 anything else. A site is kept when its
//! middle base is tier 0 and every flank base is at most `flank_max`.
//! `flank_max` 0 is the current rule.
//!
//! Two orders are offered, matching the two versions of the current rule:
//! - [`Order::R0007`]: the single-copy filter runs on the unmasked assembly
//!   (record 0007), then the tiers remove sites. This is the order the spec states.
//! - [`Order::Masked`]: bases above `flank_max` become N and the result is profiled
//!   as `cast profile` profiles a masked FASTA (single-copy filter after masking),
//!   then sites whose middle base is not tier 0 are removed. With `flank_max` 0 this
//!   is exactly `cast profile` on the agreement-masked FASTA.
//!
//! No base is ever filled from anything other than the isolate's own assembly.

use cast::profile::profile_assembly;
use std::collections::HashMap;

pub const K: usize = 31;
pub const F: usize = 15;

/// One kept site, with its position in the isolate's own assembly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct SiteRec {
    pub id: u64,
    pub allele: u8,
    pub contig: u32,
    pub offset: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Order {
    R0007,
    Masked,
}

/// Sites of the raw assembly that pass the two-tier rule, in ascending id order.
pub fn two_tier_profile(
    raw: &[Vec<u8>],
    tiers: &[Vec<u8>],
    flank_max: u8,
    order: Order,
) -> anyhow::Result<Vec<SiteRec>> {
    anyhow::ensure!(raw.len() == tiers.len(), "assembly and tiers differ in contig count");
    for (i, (s, t)) in raw.iter().zip(tiers).enumerate() {
        anyhow::ensure!(s.len() == t.len(), "contig {i}: assembly and tiers differ in length");
    }
    let input: Vec<Vec<u8>> = match order {
        Order::R0007 => raw.to_vec(),
        Order::Masked => raw
            .iter()
            .zip(tiers)
            .map(|(s, t)| {
                s.iter()
                    .zip(t)
                    .map(|(&b, &x)| if x > flank_max { b'N' } else { b })
                    .collect()
            })
            .collect(),
    };
    let (p, _) = profile_assembly(&input, K)?;
    let mut out = Vec::with_capacity(p.sites().len());
    for (s, pos) in p.sites().iter().zip(p.positions()) {
        let t = &tiers[pos.contig as usize];
        let o = pos.offset as usize;
        if t[o] != 0 {
            continue;
        }
        if t[o - F..=o + F].iter().any(|&x| x > flank_max) {
            continue;
        }
        out.push(SiteRec {
            id: s.id,
            allele: s.allele,
            contig: pos.contig,
            offset: pos.offset,
        });
    }
    Ok(out)
}

/// Counts of flank identifiers over every window of an assembly whose 31 bases are all
/// A, C, G or T (any middle base), canonical over strands. The packing is local to this
/// crate (it need not equal cast's identifier); it is used only to count copies.
pub struct WindowIndex {
    counts: HashMap<u64, u32>,
}

fn base2(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Canonical code of 30 flank bases (left 15, then right 15, codes 0..=3).
pub fn flank_code(f: &[u8; 2 * F]) -> u64 {
    let fwd = f.iter().fold(0u64, |c, &x| (c << 2) | x as u64);
    let rev = f.iter().rev().fold(0u64, |c, &x| (c << 2) | (3 - x) as u64);
    fwd.min(rev)
}

fn flanks_at(seq: &[u8], o: usize) -> Option<[u8; 2 * F]> {
    let mut f = [0u8; 2 * F];
    for i in 0..F {
        f[i] = base2(seq[o - F + i])?;
        f[F + i] = base2(seq[o + 1 + i])?;
    }
    base2(seq[o])?;
    Some(f)
}

impl WindowIndex {
    pub fn new(raw: &[Vec<u8>]) -> Self {
        let mut counts = HashMap::new();
        for s in raw {
            if s.len() < K {
                continue;
            }
            for o in F..s.len() - F {
                if let Some(f) = flanks_at(s, o) {
                    *counts.entry(flank_code(&f)).or_insert(0) += 1;
                }
            }
        }
        WindowIndex { counts }
    }
    pub fn count(&self, code: u64) -> u32 {
        self.counts.get(&code).copied().unwrap_or(0)
    }
}

/// Guard W (pre-registered, guard/PREREG.md): treat every tier 1 flank base as
/// ambiguous when counting copies. A site with more than 4 tier 1 flank bases is
/// dropped; otherwise it is kept only if, over all spellings of those bases, exactly
/// one window of the unmasked assembly (its own) carries one of the identifiers.
pub fn wildcard_guard(
    sites: &[SiteRec],
    raw: &[Vec<u8>],
    tiers: &[Vec<u8>],
    idx: &WindowIndex,
) -> Vec<SiteRec> {
    let mut out = Vec::with_capacity(sites.len());
    for s in sites {
        let (c, o) = (s.contig as usize, s.offset as usize);
        let t = &tiers[c];
        let pos: Vec<usize> = (0..2 * F)
            .filter(|&i| t[if i < F { o - F + i } else { o + 1 + i - F }] == 1)
            .collect();
        if pos.is_empty() {
            out.push(*s);
            continue;
        }
        if pos.len() > 4 {
            continue;
        }
        let Some(mut f) = flanks_at(&raw[c], o) else { continue };
        let mut codes = Vec::with_capacity(1 << (2 * pos.len()));
        for combo in 0..(1u32 << (2 * pos.len())) {
            for (j, &p) in pos.iter().enumerate() {
                f[p] = ((combo >> (2 * j)) & 3) as u8;
            }
            codes.push(flank_code(&f));
        }
        codes.sort_unstable();
        codes.dedup();
        let total: u32 = codes.iter().map(|&c| idx.count(c)).sum();
        if total == 1 {
            out.push(*s);
        }
    }
    out
}

/// Shared sites, allele differences and the identifier symmetric difference.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Cmp {
    pub n: u64,
    pub d: u64,
    pub sym_diff: u64,
}

pub fn compare(a: &[SiteRec], b: &[SiteRec]) -> Cmp {
    let (mut i, mut j) = (0, 0);
    let mut c = Cmp::default();
    while i < a.len() && j < b.len() {
        match a[i].id.cmp(&b[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                c.n += 1;
                c.d += (a[i].allele != b[j].allele) as u64;
                i += 1;
                j += 1;
            }
        }
    }
    c.sym_diff = (a.len() + b.len()) as u64 - 2 * c.n;
    c
}

/// Identifiers shared by a and b whose alleles differ.
pub fn discordant(a: &[SiteRec], b: &[SiteRec]) -> Vec<u64> {
    let (mut i, mut j) = (0, 0);
    let mut out = Vec::new();
    while i < a.len() && j < b.len() {
        match a[i].id.cmp(&b[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                if a[i].allele != b[j].allele {
                    out.push(a[i].id);
                }
                i += 1;
                j += 1;
            }
        }
    }
    out
}

pub fn contains(p: &[SiteRec], id: u64) -> bool {
    p.binary_search_by_key(&id, |s| s.id).is_ok()
}

/// Per query base: which primary alignment to truth covers it, the truth position,
/// and whether the base matches truth. Built from a minimap2 PAF with `--cs`.
pub struct Lift {
    aln: Vec<Vec<u32>>,
    tpos: Vec<Vec<u32>>,
    ok: Vec<Vec<bool>>,
    /// Target (truth contig) name of each PAF line, by line index.
    target: Vec<String>,
    /// Further (alignment, truth position) pairs of query bases covered by more
    /// than one alignment (overlapping primaries, and all secondaries).
    extra: HashMap<(u32, u32), Vec<(u32, u32)>>,
}

const NONE: u32 = u32::MAX;
const INSERTED: u32 = u32::MAX - 1;

impl Lift {
    pub fn from_paf(paf: &str, contig_names: &[String], lens: &[usize]) -> anyhow::Result<Lift> {
        let idx: HashMap<&str, usize> = contig_names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.as_str(), i))
            .collect();
        let mut aln: Vec<Vec<u32>> = lens.iter().map(|&l| vec![NONE; l]).collect();
        let mut tpos: Vec<Vec<u32>> = lens.iter().map(|&l| vec![0; l]).collect();
        let mut ok: Vec<Vec<bool>> = lens.iter().map(|&l| vec![false; l]).collect();
        let mut target = Vec::new();
        let mut extra: HashMap<(u32, u32), Vec<(u32, u32)>> = HashMap::new();
        for (ai, line) in paf.lines().enumerate() {
            let f: Vec<&str> = line.split('\t').collect();
            target.push(f.get(5).unwrap_or(&"").to_string());
            if f.len() < 12 {
                continue;
            }
            let primary = f[12..].contains(&"tp:A:P");
            if !primary && !f[12..].contains(&"tp:A:S") {
                continue;
            }
            let Some(&qi) = idx.get(f[0]) else {
                anyhow::bail!("PAF query {} not in assembly", f[0])
            };
            let qs: i64 = f[2].parse()?;
            let qe: i64 = f[3].parse()?;
            let fwd = f[4] == "+";
            let mut t: u32 = f[7].parse()?;
            let cs = f[12..]
                .iter()
                .find_map(|x| x.strip_prefix("cs:Z:"))
                .ok_or_else(|| anyhow::anyhow!("PAF line without cs tag"))?;
            let (mut q, step) = if fwd { (qs, 1i64) } else { (qe - 1, -1i64) };
            let b = cs.as_bytes();
            let mut k = 0;
            let mut set = |q: i64, t: u32, m: bool| {
                let q = q as usize;
                if primary && aln[qi][q] == NONE {
                    aln[qi][q] = ai as u32;
                    tpos[qi][q] = t;
                    ok[qi][q] = m;
                } else if t != INSERTED {
                    extra.entry((qi as u32, q as u32)).or_default().push((ai as u32, t));
                }
            };
            while k < b.len() {
                let op = b[k];
                k += 1;
                let st = k;
                match op {
                    b':' => {
                        while k < b.len() && b[k].is_ascii_digit() {
                            k += 1;
                        }
                        let n: u32 = std::str::from_utf8(&b[st..k])?.parse()?;
                        for _ in 0..n {
                            set(q, t, true);
                            q += step;
                            t += 1;
                        }
                    }
                    b'*' => {
                        k += 2;
                        set(q, t, false);
                        q += step;
                        t += 1;
                    }
                    b'+' => {
                        while k < b.len() && b[k].is_ascii_alphabetic() {
                            k += 1;
                        }
                        // Inserted query bases: aligned, but with no truth position.
                        for _ in st..k {
                            set(q, INSERTED, false);
                            q += step;
                        }
                    }
                    b'-' => {
                        while k < b.len() && b[k].is_ascii_alphabetic() {
                            k += 1;
                        }
                        t += (k - st) as u32;
                    }
                    _ => anyhow::bail!("unexpected cs op {}", op as char),
                }
            }
        }
        Ok(Lift { aln, tpos, ok, target, extra })
    }

    /// Every truth (contig, 0-based position) that the query base at (contig, offset)
    /// aligns to, over primary and secondary alignments; empty if unaligned.
    pub fn loci(&self, contig: u32, offset: u32) -> Vec<(&str, u32)> {
        let (c, o) = (contig as usize, offset as usize);
        let mut v = Vec::new();
        let a = self.aln[c][o];
        let t = self.tpos[c][o];
        if a != NONE && t != INSERTED {
            v.push((self.target[a as usize].as_str(), t));
        }
        if let Some(e) = self.extra.get(&(contig, offset)) {
            v.extend(e.iter().map(|&(a, t)| (self.target[a as usize].as_str(), t)));
        }
        v
    }

    /// Name class of the site whose middle base is at (contig, offset):
    /// 0 every window base sits in one ungapped alignment to truth and all 30 flank
    /// bases match (the name is the truth name); 1 aligned but the flanks differ or
    /// the window holds an indel (wrong name); 2 some window base is unaligned.
    pub fn name_class(&self, contig: u32, offset: u32) -> u8 {
        let (c, o) = (contig as usize, offset as usize);
        let a = &self.aln[c][o - F..=o + F];
        if a.iter().any(|&x| x == NONE) {
            return 2;
        }
        if a.iter().any(|&x| x != a[0]) {
            return 1;
        }
        let tp = &self.tpos[c][o - F..=o + F];
        let dir = tp[1] as i64 - tp[0] as i64;
        if tp.contains(&INSERTED) || dir.abs() != 1 || tp.windows(2).any(|w| w[1] as i64 - w[0] as i64 != dir) {
            return 1;
        }
        let ok = &self.ok[c][o - F..=o + F];
        if ok.iter().enumerate().any(|(i, &m)| i != F && !m) {
            return 1;
        }
        0
    }
}
