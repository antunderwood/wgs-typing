//! Mutation set object (candidates C1 and C10, analysis/c1_mutation_set):
//! a public, byte-deterministic serialisation of a profile in which each site is
//! named by a cryptographic hash of its flanks, with the base published beside
//! it, so that "site absent" and "shared site, different base" stay distinct.
//!
//! This is a study format, not part of the spec. It carries the spec version
//! and is refused across versions like a profile.
//!
//! Layout, integers little-endian:
//!
//! ```text
//!   8 bytes   "CASTMSO1"
//!   1 byte    length L of the spec version string, then L bytes ASCII
//!   1 byte    k
//!   1 byte    input type: 0 = assembly, 1 = reads
//!   1 byte    site hash: 1 = first 8 bytes of SHA-256("CAST-site" 0x00 version 0x00 k id_le),
//!             read as a big-endian u64
//!   mask summary
//!   1 byte    mask kind: 0 = none (assembly only), 1 = per-base read mask
//!   8 bytes   bases masked (u64; 0 when kind is 0)
//!   32 bytes  SHA-256 of the source profile's hashed part (record 0010)
//!   8 bytes   site count N (u64)
//!   1 byte    Rice parameter b
//!   8 bytes   byte length R of the Rice part (u64)
//!   R bytes   site hashes, ascending, as gaps from the previous one (the first
//!             from 0); each gap g is q = g >> b ones, a zero, then the low b bits,
//!             most significant first; bits packed most significant first, the last
//!             byte padded with zeros
//!   ceil(N/4) bytes  alleles in hash order, 2 bits each (A=0, C=1, G=2, T=3), first
//!             site in the two most significant bits, padded with zeros
//! ```
//!
//! b = max(0, floor(log2(2^64 / N))), so the Rice part is close to the entropy of
//! a random N-subset of 2^64 (about 64 - log2 N + 1.44 bits per site).

use cast::{InputType, Profile};
use sha2::{Digest, Sha256};
use thiserror::Error;

const MAGIC: &[u8; 8] = b"CASTMSO1";

/// A decoded mutation set object: site hashes ascending, alleles in the same order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MutationSet {
    pub spec_version: String,
    pub k: u8,
    pub input_type: u8,
    pub mask_kind: u8,
    pub bases_masked: u64,
    pub profile_hash: [u8; 32],
    pub hashes: Vec<u64>,
    /// 0 to 3 (A, C, G, T).
    pub alleles: Vec<u8>,
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum MsoError {
    #[error("two sites of one profile have the same 64-bit site hash {0:016x}")]
    HashCollision(u64),
    #[error("not a mutation set object: {0}")]
    Bad(String),
    #[error("cannot compare objects of different spec versions or k")]
    Version,
}

/// The 64-bit site hash of a packed flank identifier.
pub fn site_hash64(spec_version: &str, k: u8, id: u64) -> u64 {
    let mut h = Sha256::new();
    h.update(b"CAST-site\0");
    h.update(spec_version.as_bytes());
    h.update([0u8, k]);
    h.update(id.to_le_bytes());
    let d = h.finalize();
    u64::from_be_bytes(d[..8].try_into().expect("8 bytes"))
}

/// Rice parameter for N values spread over 2^64.
pub fn rice_param(n: u64) -> u8 {
    if n <= 1 {
        return 63;
    }
    // floor(log2(2^64 / n)) = 64 - ceil(log2 n), and ceil(log2 n) = 64 - lz(n - 1).
    ((n - 1).leading_zeros() as u8).min(63)
}

struct BitW {
    out: Vec<u8>,
    cur: u8,
    used: u8,
}

impl BitW {
    fn bit(&mut self, b: bool) {
        self.cur = (self.cur << 1) | b as u8;
        self.used += 1;
        if self.used == 8 {
            self.out.push(self.cur);
            self.cur = 0;
            self.used = 0;
        }
    }
    fn bits(&mut self, v: u64, n: u8) {
        for i in (0..n).rev() {
            self.bit((v >> i) & 1 == 1);
        }
    }
    fn finish(mut self) -> Vec<u8> {
        if self.used > 0 {
            self.out.push(self.cur << (8 - self.used));
        }
        self.out
    }
}

/// Rice-code ascending values as gaps. Returns the bytes.
pub fn rice_encode(sorted: &[u64], b: u8) -> Vec<u8> {
    let mut w = BitW {
        out: Vec::with_capacity(sorted.len() * (b as usize + 2) / 8 + 1),
        cur: 0,
        used: 0,
    };
    let mut prev = 0u64;
    for &x in sorted {
        let g = x - prev;
        prev = x;
        let q = if b == 64 { 0 } else { g >> b };
        for _ in 0..q {
            w.bit(true);
        }
        w.bit(false);
        w.bits(g, b);
    }
    w.finish()
}

/// Decode `n` Rice-coded gaps back to ascending values.
pub fn rice_decode(bytes: &[u8], n: usize, b: u8) -> Option<Vec<u64>> {
    let mut out = Vec::with_capacity(n);
    let mut pos = 0usize; // bit position
    let total = bytes.len() * 8;
    let bit = |p: usize| (bytes[p >> 3] >> (7 - (p & 7))) & 1 == 1;
    let mut prev = 0u64;
    for _ in 0..n {
        let mut q = 0u64;
        loop {
            if pos >= total {
                return None;
            }
            let v = bit(pos);
            pos += 1;
            if !v {
                break;
            }
            q += 1;
        }
        if pos + b as usize > total {
            return None;
        }
        let mut r = 0u64;
        for _ in 0..b {
            r = (r << 1) | bit(pos) as u64;
            pos += 1;
        }
        let g = (q << b) | r;
        prev = prev.checked_add(g)?;
        out.push(prev);
    }
    Some(out)
}

fn pack_alleles(a: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; a.len().div_ceil(4)];
    for (i, &x) in a.iter().enumerate() {
        out[i / 4] |= x << (6 - 2 * (i % 4));
    }
    out
}

fn unpack_alleles(b: &[u8], n: usize) -> Vec<u8> {
    (0..n).map(|i| (b[i / 4] >> (6 - 2 * (i % 4))) & 3).collect()
}

fn code(a: u8) -> u8 {
    match a {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => unreachable!("allele is A, C, G or T"),
    }
}

/// Build the object from a profile. Refuses a profile with a 64-bit hash collision.
pub fn from_profile(p: &Profile) -> Result<MutationSet, MsoError> {
    let v = p.spec_version();
    let mut pairs: Vec<(u64, u8)> = p
        .sites()
        .iter()
        .map(|s| (site_hash64(v, p.k(), s.id), code(s.allele)))
        .collect();
    pairs.sort_unstable();
    for w in pairs.windows(2) {
        if w[0].0 == w[1].0 {
            return Err(MsoError::HashCollision(w[0].0));
        }
    }
    let ph = Sha256::digest(cast::io::hashed_bytes(p));
    Ok(MutationSet {
        spec_version: v.to_string(),
        k: p.k(),
        input_type: match p.input_type() {
            InputType::Assembly => 0,
            InputType::Reads => 1,
        },
        mask_kind: 0,
        bases_masked: 0,
        profile_hash: ph.into(),
        hashes: pairs.iter().map(|x| x.0).collect(),
        alleles: pairs.iter().map(|x| x.1).collect(),
    })
}

/// Serialise. Same object, same bytes.
pub fn to_bytes(m: &MutationSet) -> Vec<u8> {
    let n = m.hashes.len() as u64;
    let b = rice_param(n);
    let rice = rice_encode(&m.hashes, b);
    let mut out = Vec::with_capacity(rice.len() + m.alleles.len() / 4 + 128);
    out.extend_from_slice(MAGIC);
    out.push(m.spec_version.len() as u8);
    out.extend_from_slice(m.spec_version.as_bytes());
    out.push(m.k);
    out.push(m.input_type);
    out.push(1);
    out.push(m.mask_kind);
    out.extend_from_slice(&m.bases_masked.to_le_bytes());
    out.extend_from_slice(&m.profile_hash);
    out.extend_from_slice(&n.to_le_bytes());
    out.push(b);
    out.extend_from_slice(&(rice.len() as u64).to_le_bytes());
    out.extend_from_slice(&rice);
    out.extend_from_slice(&pack_alleles(&m.alleles));
    out
}

/// Parse and check an object.
pub fn from_bytes(x: &[u8]) -> Result<MutationSet, MsoError> {
    let bad = |s: &str| MsoError::Bad(s.to_string());
    let mut at = 0usize;
    let mut take = |n: usize| -> Result<&[u8], MsoError> {
        let s = x.get(at..at + n).ok_or_else(|| bad("too short"))?;
        at += n;
        Ok(s)
    };
    if take(8)? != MAGIC {
        return Err(bad("magic"));
    }
    let vl = take(1)?[0] as usize;
    let spec_version =
        String::from_utf8(take(vl)?.to_vec()).map_err(|_| bad("spec version not ASCII"))?;
    let k = take(1)?[0];
    let input_type = take(1)?[0];
    if take(1)?[0] != 1 {
        return Err(bad("unknown site hash"));
    }
    let mask_kind = take(1)?[0];
    let bases_masked = u64::from_le_bytes(take(8)?.try_into().unwrap());
    let profile_hash: [u8; 32] = take(32)?.try_into().unwrap();
    let n = u64::from_le_bytes(take(8)?.try_into().unwrap()) as usize;
    let b = take(1)?[0];
    if b != rice_param(n as u64) {
        return Err(bad("Rice parameter is not the canonical one"));
    }
    let rl = u64::from_le_bytes(take(8)?.try_into().unwrap()) as usize;
    let rice = take(rl)?;
    let hashes = rice_decode(rice, n, b).ok_or_else(|| bad("Rice part"))?;
    let alleles = unpack_alleles(take(n.div_ceil(4))?, n);
    if at != x.len() {
        return Err(bad("trailing bytes"));
    }
    if hashes.windows(2).any(|w| w[0] >= w[1]) {
        return Err(bad("site hashes not strictly ascending"));
    }
    let m = MutationSet {
        spec_version,
        k,
        input_type,
        mask_kind,
        bases_masked,
        profile_hash,
        hashes,
        alleles,
    };
    // Canonical form: re-encoding must give the same bytes.
    if to_bytes(&m) != x {
        return Err(bad("not in canonical form"));
    }
    Ok(m)
}

/// `d` and `n` from two objects alone.
pub fn distance(a: &MutationSet, b: &MutationSet) -> Result<cast::Comparison, MsoError> {
    if a.spec_version != b.spec_version || a.k != b.k {
        return Err(MsoError::Version);
    }
    let (ha, hb) = (&a.hashes, &b.hashes);
    let (mut i, mut j, mut d, mut n) = (0, 0, 0u64, 0u64);
    while i < ha.len() && j < hb.len() {
        match ha[i].cmp(&hb[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                n += 1;
                d += (a.alleles[i] != b.alleles[j]) as u64;
                i += 1;
                j += 1;
            }
        }
    }
    Ok(cast::Comparison { d, n })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rice_round_trip() {
        let small: Vec<u64> = vec![0, 1, 5, 9, 30];
        for b in [0u8, 1, 2, 3] {
            assert_eq!(rice_decode(&rice_encode(&small, b), 5, b).unwrap(), small);
        }
        let v: Vec<u64> = vec![0, 1, 5, 1 << 40, (1 << 40) + 3, u64::MAX - 1, u64::MAX];
        let b = rice_param(v.len() as u64);
        assert_eq!(rice_decode(&rice_encode(&v, b), v.len(), b).unwrap(), v);
    }

    #[test]
    fn rice_param_values() {
        assert_eq!(rice_param(2), 63);
        assert_eq!(rice_param(4), 62);
        assert_eq!(rice_param(5), 61);
        assert_eq!(rice_param(1 << 22), 42);
        assert_eq!(rice_param((1 << 22) + 1), 41);
    }

    #[test]
    fn alleles_round_trip() {
        let a = vec![0, 1, 2, 3, 3, 2, 1];
        assert_eq!(unpack_alleles(&pack_alleles(&a), a.len()), a);
    }
}
