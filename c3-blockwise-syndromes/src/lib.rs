//! Blockwise syndrome objects: candidate C3 (revised), a study object, not SPEC.
//!
//! An isolate publishes, per block of the site universe, the odd power sums of its
//! (site, allele) elements over GF(2^64), plus the site count of the block. Two
//! such objects give, for every block whose symmetric difference holds at most `c`
//! elements, that exact difference (PinSketch, Dodis et al. 2004; as in the
//! minisketch library). A differing allele at a shared site gives two elements
//! with the same identifier; a site present on one side only gives one.
//!
//! Blocks are `site_hash(id) % blocks`, so they need no reference. A block whose
//! difference holds more than `c` elements fails to decode and is reported as lost.
//! The object never returns a partial or guessed block: a decode is accepted only
//! if the locator polynomial splits into distinct roots, every root is a well
//! formed element of this block, and `extra` further syndromes that were not used
//! to decode agree with the recovered set.
//!
//! Element encoding, lossless: `(1 << 62) | (id << 2) | allele`. Site identifiers
//! are below 2^60 (k <= 31), so bits 62 and 63 are a fixed tag that a spurious
//! root matches with probability 1/4.
//!
//! File layout, little-endian:
//!
//! ```text
//!   8 bytes   "CASTSYND"
//!   1 byte    length L of the spec version string, then L bytes ASCII
//!   1 byte    k
//!  32 bytes   SHA-256 profile hash of the source profile
//!   4 bytes   block count B (u32)
//!   1 byte    capacity c
//!   1 byte    extra (verification) syndromes e
//!   B x (4 + 8 (c + e)) bytes: site count (u32), then odd power sums
//!             S1, S3, ..., S(2(c+e)-1) as u64
//! ```

use cast::{Profile, Site};
use cast::site_hash;
use sha2::{Digest, Sha256};
use std::path::Path;
use thiserror::Error;

// ---------------------------------------------------------------------------
// GF(2^64), modulus x^64 + x^4 + x^3 + x + 1.

#[inline]
fn clmul_soft(a: u64, b: u64) -> u128 {
    let a = a as u128;
    let mut r: u128 = 0;
    let mut b = b;
    let mut i = 0;
    while b != 0 {
        let m = ((b & 1) as u128).wrapping_neg();
        r ^= (a << i) & m;
        b >>= 1;
        i += 1;
    }
    r
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq,sse2")]
unsafe fn clmul_hw(a: u64, b: u64) -> u128 {
    use std::arch::x86_64::*;
    let x = _mm_set_epi64x(0, a as i64);
    let y = _mm_set_epi64x(0, b as i64);
    let r = _mm_clmulepi64_si128(x, y, 0);
    let lo = _mm_cvtsi128_si64(r) as u64;
    let hi = _mm_cvtsi128_si64(_mm_unpackhi_epi64(r, r)) as u64;
    ((hi as u128) << 64) | lo as u128
}

/// Carry-less product. Uses the CPU instruction where present; the software
/// loop gives the same bits (tested), so output does not depend on the machine.
#[inline]
fn clmul(a: u64, b: u64) -> u128 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("pclmulqdq") {
            return unsafe { clmul_hw(a, b) };
        }
    }
    clmul_soft(a, b)
}

#[inline]
fn reduce(x: u128) -> u64 {
    let lo = x as u64;
    let hi = (x >> 64) as u64;
    // hi * x^64 = hi * (x^4 + x^3 + x + 1); the overflow of that is at most 4 bits.
    let t = (hi as u128) ^ ((hi as u128) << 1) ^ ((hi as u128) << 3) ^ ((hi as u128) << 4);
    let t_hi = (t >> 64) as u64;
    let t2 = t_hi ^ (t_hi << 1) ^ (t_hi << 3) ^ (t_hi << 4);
    lo ^ (t as u64) ^ t2
}

/// Product in GF(2^64).
#[inline]
pub fn gf_mul(a: u64, b: u64) -> u64 {
    reduce(clmul(a, b))
}

#[inline]
fn gf_sqr(a: u64) -> u64 {
    gf_mul(a, a)
}

fn gf_inv(a: u64) -> u64 {
    assert!(a != 0, "inverse of zero");
    // a^(2^64 - 2)
    let mut result = 1u64;
    let mut base = a;
    let mut e: u64 = u64::MAX - 1;
    while e != 0 {
        if e & 1 == 1 {
            result = gf_mul(result, base);
        }
        base = gf_sqr(base);
        e >>= 1;
    }
    result
}

// ---------------------------------------------------------------------------
// Polynomials over GF(2^64), coefficient i is the coefficient of x^i, trimmed.

type Poly = Vec<u64>;

fn trim(mut p: Poly) -> Poly {
    while p.last() == Some(&0) {
        p.pop();
    }
    p
}

fn deg(p: &Poly) -> isize {
    p.len() as isize - 1
}

fn poly_rem(a: &Poly, m: &Poly) -> Poly {
    let mut r = a.clone();
    let dm = deg(m);
    let lead = *m.last().unwrap();
    let lead_inv = if lead == 1 { 1 } else { gf_inv(lead) };
    while deg(&r) >= dm {
        let shift = (deg(&r) - dm) as usize;
        let f = gf_mul(*r.last().unwrap(), lead_inv);
        for (i, &c) in m.iter().enumerate() {
            r[i + shift] ^= gf_mul(f, c);
        }
        r = trim(r);
    }
    r
}

fn poly_divexact(a: &Poly, m: &Poly) -> Poly {
    let mut r = a.clone();
    let dm = deg(m);
    let lead_inv = gf_inv(*m.last().unwrap());
    let mut q = vec![0u64; (deg(a) - dm + 1).max(0) as usize];
    while deg(&r) >= dm {
        let shift = (deg(&r) - dm) as usize;
        let f = gf_mul(*r.last().unwrap(), lead_inv);
        q[shift] = f;
        for (i, &c) in m.iter().enumerate() {
            r[i + shift] ^= gf_mul(f, c);
        }
        r = trim(r);
    }
    debug_assert!(r.is_empty());
    trim(q)
}

fn poly_mulmod(a: &Poly, b: &Poly, m: &Poly) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut r = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            r[i + j] ^= gf_mul(x, y);
        }
    }
    poly_rem(&trim(r), m)
}

fn poly_gcd(a: &Poly, b: &Poly) -> Poly {
    let (mut a, mut b) = (a.clone(), b.clone());
    while !b.is_empty() {
        let r = poly_rem(&a, &b);
        a = b;
        b = r;
    }
    a
}

fn poly_add(a: &Poly, b: &Poly) -> Poly {
    let mut r = vec![0u64; a.len().max(b.len())];
    for (i, &x) in a.iter().enumerate() {
        r[i] ^= x;
    }
    for (i, &x) in b.iter().enumerate() {
        r[i] ^= x;
    }
    trim(r)
}

/// Does monic `p` divide x^(2^64) - x, so that it is a product of distinct linear
/// factors over GF(2^64)?
fn splits_distinct(p: &Poly) -> bool {
    if deg(p) <= 1 {
        return true;
    }
    let x: Poly = poly_rem(&vec![0, 1], p);
    let mut y = x.clone();
    for _ in 0..64 {
        y = poly_mulmod(&y, &y, p);
    }
    y == x
}

/// Roots of a monic `p` known to split into distinct linear factors. Berlekamp
/// trace algorithm with the fixed sequence beta = x^0, x^1, ... (deterministic).
fn find_roots(p: &Poly, out: &mut Vec<u64>) -> bool {
    match deg(p) {
        d if d < 1 => true,
        1 => {
            // p = p0 + x  (monic)
            out.push(gf_mul(p[0], gf_inv(p[1])));
            true
        }
        _ => {
            for i in 0..64 {
                let beta = 1u64 << i;
                let bx = poly_rem(&vec![0, beta], p);
                let mut t = bx.clone();
                let mut acc = bx;
                for _ in 1..64 {
                    t = poly_mulmod(&t, &t, p);
                    acc = poly_add(&acc, &t);
                }
                let g = poly_gcd(p, &acc);
                let dg = deg(&g);
                if dg >= 1 && dg < deg(p) {
                    let h = poly_divexact(p, &g);
                    return find_roots(&g, out) && find_roots(&h, out);
                }
            }
            false
        }
    }
}

/// Berlekamp-Massey on syndromes s[0..2c] (s[i] is S_{i+1}). Returns the
/// connection polynomial Lambda (Lambda[0] = 1) and its length L.
fn berlekamp_massey(s: &[u64]) -> (Poly, usize) {
    let mut c: Poly = vec![1];
    let mut b: Poly = vec![1];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;
    for n in 0..s.len() {
        let mut d = s[n];
        for i in 1..=l {
            if i < c.len() {
                d ^= gf_mul(c[i], s[n - i]);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = gf_mul(d, gf_inv(bb));
            let t = c.clone();
            let need = b.len() + m;
            if c.len() < need {
                c.resize(need, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                c[i + m] ^= gf_mul(coef, bi);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    (trim(c), l)
}

// ---------------------------------------------------------------------------
// Elements and blocks.

const TAG: u64 = 1 << 62;
const TAG_MASK: u64 = 3 << 62;

/// The field element for one (site, allele) pair.
pub fn element(site: &Site) -> u64 {
    let code = match site.allele {
        b'A' => 0u64,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        other => panic!("allele {other} is not A, C, G or T"),
    };
    TAG | (site.id << 2) | code
}

fn element_site(e: u64) -> Option<Site> {
    if e & TAG_MASK != TAG {
        return None;
    }
    let v = e & !TAG_MASK;
    Some(Site {
        id: v >> 2,
        allele: b"ACGT"[(v & 3) as usize],
    })
}

/// Longest run of one base inside either 15-base flank of a site identifier
/// (k = 31). The run never crosses the middle base, so this depends on the
/// identifier only and every lab computes the same value with no reference.
pub fn max_flank_homopolymer(id: u64) -> u32 {
    let mut best = 0;
    for flank in [id >> 30, id & ((1 << 30) - 1)] {
        let mut run = 0;
        let mut prev = 4u64;
        for i in (0..15).rev() {
            let b = (flank >> (2 * i)) & 3;
            run = if b == prev { run + 1 } else { 1 };
            prev = b;
            best = best.max(run);
        }
    }
    best
}

/// Block of a site identifier.
pub fn block_of(id: u64, blocks: u32) -> u32 {
    (site_hash(id) % blocks as u64) as u32
}

/// Odd power sums S1, S3, ..., S(2t-1) of one element, xored into `acc`.
fn add_element(acc: &mut [u64], e: u64) {
    let e2 = gf_sqr(e);
    let mut p = e;
    for a in acc.iter_mut() {
        *a ^= p;
        p = gf_mul(p, e2);
    }
}

/// One isolate's published object.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SyndromeObject {
    pub spec_version: String,
    pub k: u8,
    pub profile_hash: [u8; 32],
    pub blocks: u32,
    pub capacity: u8,
    pub extra: u8,
    /// Site count per block.
    pub counts: Vec<u32>,
    /// `blocks * (capacity + extra)` odd power sums, block-major.
    pub syndromes: Vec<u64>,
}

#[derive(Debug, Error)]
pub enum SyndromeError {
    #[error("cannot compare objects of different spec versions: {a} and {b}")]
    SpecVersion { a: String, b: String },
    #[error("objects differ in k, block count, capacity or extra syndromes")]
    Layout,
    #[error("bad syndrome file: {0}")]
    Format(String),
    #[error(transparent)]
    Io(#[from] std::io::Error),
}

impl SyndromeObject {
    /// Build from a profile. `capacity + extra` must be 1 to 64.
    pub fn from_profile(p: &Profile, blocks: u32, capacity: u8, extra: u8) -> Self {
        Self::from_sites(p, p.sites(), blocks, capacity, extra)
    }

    /// Build from a subset of a profile's sites (for site-universe filters in
    /// study runs). The header still names the whole source profile.
    pub fn from_sites(p: &Profile, sites: &[Site], blocks: u32, capacity: u8, extra: u8) -> Self {
        assert!(blocks >= 1);
        let t = capacity as usize + extra as usize;
        assert!((1..=64).contains(&t));
        let mut counts = vec![0u32; blocks as usize];
        let mut syndromes = vec![0u64; blocks as usize * t];
        for s in sites {
            let b = block_of(s.id, blocks) as usize;
            counts[b] += 1;
            add_element(&mut syndromes[b * t..(b + 1) * t], element(s));
        }
        let mut profile_hash = [0u8; 32];
        profile_hash.copy_from_slice(&Sha256::digest(cast::io::hashed_bytes(p)));
        SyndromeObject {
            spec_version: p.spec_version().to_string(),
            k: p.k(),
            profile_hash,
            blocks,
            capacity,
            extra,
            counts,
            syndromes,
        }
    }

    /// Keep only the first `capacity + extra` syndromes per block. Power sums are a
    /// prefix code, so a smaller object is a truncation of a bigger one.
    pub fn truncate(&self, capacity: u8, extra: u8) -> Self {
        let t_old = self.capacity as usize + self.extra as usize;
        let t = capacity as usize + extra as usize;
        assert!(t <= t_old && t >= 1);
        let mut syndromes = Vec::with_capacity(self.blocks as usize * t);
        for b in 0..self.blocks as usize {
            syndromes.extend_from_slice(&self.syndromes[b * t_old..b * t_old + t]);
        }
        SyndromeObject {
            capacity,
            extra,
            syndromes,
            ..self.clone()
        }
    }

    fn per_block(&self) -> usize {
        self.capacity as usize + self.extra as usize
    }

    pub fn to_bytes(&self) -> Vec<u8> {
        let mut v = Vec::new();
        v.extend_from_slice(b"CASTSYND");
        v.push(self.spec_version.len() as u8);
        v.extend_from_slice(self.spec_version.as_bytes());
        v.push(self.k);
        v.extend_from_slice(&self.profile_hash);
        v.extend_from_slice(&self.blocks.to_le_bytes());
        v.push(self.capacity);
        v.push(self.extra);
        let t = self.per_block();
        for b in 0..self.blocks as usize {
            v.extend_from_slice(&self.counts[b].to_le_bytes());
            for s in &self.syndromes[b * t..(b + 1) * t] {
                v.extend_from_slice(&s.to_le_bytes());
            }
        }
        v
    }

    pub fn from_bytes(v: &[u8]) -> Result<Self, SyndromeError> {
        let bad = |m: &str| SyndromeError::Format(m.to_string());
        let mut i = 0usize;
        let mut take = |n: usize| -> Result<&[u8], SyndromeError> {
            if i + n > v.len() {
                return Err(bad("truncated"));
            }
            let s = &v[i..i + n];
            i += n;
            Ok(s)
        };
        if take(8)? != b"CASTSYND" {
            return Err(bad("magic"));
        }
        let l = take(1)?[0] as usize;
        let spec_version = String::from_utf8(take(l)?.to_vec()).map_err(|_| bad("version"))?;
        let k = take(1)?[0];
        let mut profile_hash = [0u8; 32];
        profile_hash.copy_from_slice(take(32)?);
        let blocks = u32::from_le_bytes(take(4)?.try_into().unwrap());
        let capacity = take(1)?[0];
        let extra = take(1)?[0];
        let t = capacity as usize + extra as usize;
        if blocks == 0 || t == 0 {
            return Err(bad("empty layout"));
        }
        let mut counts = Vec::with_capacity(blocks as usize);
        let mut syndromes = Vec::with_capacity(blocks as usize * t);
        for _ in 0..blocks {
            counts.push(u32::from_le_bytes(take(4)?.try_into().unwrap()));
            for _ in 0..t {
                syndromes.push(u64::from_le_bytes(take(8)?.try_into().unwrap()));
            }
        }
        if take(1).is_ok() {
            return Err(bad("trailing bytes"));
        }
        Ok(SyndromeObject {
            spec_version,
            k,
            profile_hash,
            blocks,
            capacity,
            extra,
            counts,
            syndromes,
        })
    }

    pub fn write(&self, path: &Path) -> Result<(), SyndromeError> {
        std::fs::write(path, self.to_bytes())?;
        Ok(())
    }

    pub fn read(path: &Path) -> Result<Self, SyndromeError> {
        Self::from_bytes(&std::fs::read(path)?)
    }
}

/// Outcome of decoding one block.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BlockDecode {
    /// The exact symmetric difference, sorted.
    Decoded(Vec<u64>),
    /// More than `capacity` elements differ, or the checks failed.
    Lost,
}

/// Decode one block from the xor of two blocks' odd power sums.
pub fn decode_block(diff: &[u64], capacity: usize, block: u32, blocks: u32) -> BlockDecode {
    if diff.iter().all(|&x| x == 0) {
        return BlockDecode::Decoded(Vec::new());
    }
    if capacity == 0 {
        return BlockDecode::Lost;
    }
    // Full syndromes S1..S2c from odd ones: S_2i = S_i^2 in characteristic 2.
    let mut s = vec![0u64; 2 * capacity];
    for i in 1..=2 * capacity {
        s[i - 1] = if i % 2 == 1 {
            diff[(i - 1) / 2]
        } else {
            gf_sqr(s[i / 2 - 1])
        };
    }
    let (lambda, l) = berlekamp_massey(&s);
    if l == 0 || l > capacity || deg(&lambda) != l as isize {
        return BlockDecode::Lost;
    }
    // Roots of the reversed polynomial are the elements.
    let mut p: Poly = lambda.iter().rev().copied().collect();
    let lead = gf_inv(*p.last().unwrap());
    for c in p.iter_mut() {
        *c = gf_mul(*c, lead);
    }
    let p = trim(p);
    if p.first() == Some(&0) || p.is_empty() {
        // zero is a root: not an element
        return BlockDecode::Lost;
    }
    if !splits_distinct(&p) {
        return BlockDecode::Lost;
    }
    let mut roots = Vec::with_capacity(l);
    if !find_roots(&p, &mut roots) || roots.len() != l {
        return BlockDecode::Lost;
    }
    for &r in &roots {
        match element_site(r) {
            Some(site) if block_of(site.id, blocks) == block => {}
            _ => return BlockDecode::Lost,
        }
    }
    // All published syndromes, including the extra ones, must agree.
    let mut check = vec![0u64; diff.len()];
    for &r in &roots {
        add_element(&mut check, r);
    }
    if check != diff {
        return BlockDecode::Lost;
    }
    roots.sort_unstable();
    BlockDecode::Decoded(roots)
}

/// What two objects give, from the objects alone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SyndromeComparison {
    pub blocks: u32,
    pub blocks_decoded: u32,
    /// Differing alleles at shared sites, in decoded blocks only.
    pub d: u64,
    /// Shared sites in decoded blocks only.
    pub n: u64,
    /// Sites present in one object only, in decoded blocks.
    pub one_sided: u64,
    /// The differing site identifiers, sorted, in decoded blocks.
    pub differing_sites: Vec<u64>,
    /// Per block: Some(symmetric difference size) or None if lost.
    pub per_block: Vec<Option<u32>>,
}

/// Decode every block, using the first `capacity` syndromes to decode and all
/// the others (at least `extra` of them) to check.
pub fn compare(
    a: &SyndromeObject,
    b: &SyndromeObject,
    capacity: u8,
) -> Result<SyndromeComparison, SyndromeError> {
    if a.spec_version != b.spec_version {
        return Err(SyndromeError::SpecVersion {
            a: a.spec_version.clone(),
            b: b.spec_version.clone(),
        });
    }
    if a.k != b.k || a.blocks != b.blocks || a.per_block() != b.per_block() {
        return Err(SyndromeError::Layout);
    }
    assert!(capacity as usize <= a.per_block());
    let t = a.per_block();
    let mut out = SyndromeComparison {
        blocks: a.blocks,
        blocks_decoded: 0,
        d: 0,
        n: 0,
        one_sided: 0,
        differing_sites: Vec::new(),
        per_block: Vec::with_capacity(a.blocks as usize),
    };
    let mut diff = vec![0u64; t];
    for blk in 0..a.blocks as usize {
        for j in 0..t {
            diff[j] = a.syndromes[blk * t + j] ^ b.syndromes[blk * t + j];
        }
        match decode_block(&diff, capacity as usize, blk as u32, a.blocks) {
            BlockDecode::Lost => out.per_block.push(None),
            BlockDecode::Decoded(elems) => {
                out.blocks_decoded += 1;
                out.per_block.push(Some(elems.len() as u32));
                let mut ids: Vec<u64> = elems
                    .iter()
                    .map(|&e| element_site(e).unwrap().id)
                    .collect();
                ids.sort_unstable();
                let mut i = 0;
                let mut snp = 0u64;
                let mut single = 0u64;
                while i < ids.len() {
                    if i + 1 < ids.len() && ids[i] == ids[i + 1] {
                        out.differing_sites.push(ids[i]);
                        snp += 1;
                        i += 2;
                    } else {
                        single += 1;
                        i += 1;
                    }
                }
                let tot = a.counts[blk] as u64 + b.counts[blk] as u64;
                // |A_b| + |B_b| = 2 * shared + one-sided
                out.n += (tot - single) / 2;
                out.d += snp;
                out.one_sided += single;
            }
        }
    }
    out.differing_sites.sort_unstable();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hardware_and_software_clmul_agree() {
        let mut x = 0x0123_4567_89ab_cdefu64;
        for _ in 0..10_000 {
            x = cast::site_hash(x);
            let y = cast::site_hash(x ^ 0x55);
            assert_eq!(clmul(x, y), clmul_soft(x, y));
        }
    }

    #[test]
    fn field_inverse() {
        for &a in &[1u64, 2, 3, 0xdead_beef, u64::MAX, 1 << 63] {
            assert_eq!(gf_mul(a, gf_inv(a)), 1);
        }
    }

    #[test]
    fn field_distributive() {
        let (a, b, c) = (0x1234_5678_9abc_def0u64, 0xfedc_ba98_7654_3210, 0x0f0f_f0f0_1234_4321);
        assert_eq!(gf_mul(a, b ^ c), gf_mul(a, b) ^ gf_mul(a, c));
        assert_eq!(gf_mul(gf_mul(a, b), c), gf_mul(a, gf_mul(b, c)));
    }

    fn syn(elems: &[u64], t: usize) -> Vec<u64> {
        let mut acc = vec![0u64; t];
        for &e in elems {
            add_element(&mut acc, e);
        }
        acc
    }

    #[test]
    fn decodes_small_difference() {
        let blocks = 1u32;
        let elems: Vec<u64> = (1..=5u64)
            .map(|i| element(&Site { id: i * 7919, allele: b"ACGT"[(i % 4) as usize] }))
            .collect();
        let d = syn(&elems, 12);
        let mut want = elems.clone();
        want.sort_unstable();
        assert_eq!(decode_block(&d, 10, 0, blocks), BlockDecode::Decoded(want));
    }
}
