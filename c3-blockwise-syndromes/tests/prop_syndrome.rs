//! Blockwise syndrome objects (candidate C3 revised): randomised tests.
//!
//! 1. Under capacity, a block decodes to exactly the symmetric difference.
//! 2. Over capacity, a block is lost or exact, never wrong (no silent miscorrection).
//! 3. End to end on random assemblies: in decoded blocks, the differing sites and
//!    n equal the full-profile truth restricted to those blocks; comparison is
//!    symmetric; self comparison is d = 0 with every block decoded.
//! 4. Serialisation round trips; a truncated object equals one built smaller.
//!
//! Run: cargo test --release --test prop_syndrome

use c3_syndrome::{block_of, compare, decode_block, element, BlockDecode, SyndromeObject};
use cast::{profile_assembly, Profile, Site};
use proptest::prelude::*;
use std::collections::{BTreeMap, BTreeSet};

fn odd_sums(elems: &[u64], t: usize) -> Vec<u64> {
    // Reference: compute power sums by repeated multiplication, independent of the
    // crate's incremental loop.
    let mut acc = vec![0u64; t];
    for &e in elems {
        for (j, a) in acc.iter_mut().enumerate() {
            let p = 2 * j as u32 + 1;
            let mut x = 1u64;
            for _ in 0..p {
                x = c3_syndrome::gf_mul(x, e);
            }
            *a ^= x;
        }
    }
    acc
}

fn elems_from(ids: &BTreeSet<u64>, alleles: &[u8]) -> Vec<u64> {
    ids.iter()
        .zip(alleles.iter().cycle())
        .map(|(&id, &a)| element(&Site { id, allele: b"ACGT"[(a % 4) as usize] }))
        .collect()
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(200))]

    #[test]
    fn under_capacity_is_exact(
        ids in proptest::collection::btree_set(0u64..(1u64 << 60), 0..=10),
        alleles in proptest::collection::vec(0u8..4, 1..4),
        extra in 0u8..3,
    ) {
        let c = 10usize;
        let e = elems_from(&ids, &alleles);
        let d = odd_sums(&e, c + extra as usize);
        let mut want = e.clone();
        want.sort_unstable();
        prop_assert_eq!(decode_block(&d, c, 0, 1), BlockDecode::Decoded(want));
    }

    #[test]
    fn over_capacity_is_lost_or_exact(
        ids in proptest::collection::btree_set(0u64..(1u64 << 60), 4..=40),
        alleles in proptest::collection::vec(0u8..4, 1..4),
        c in 3usize..=10,
        extra in 1u8..3,
    ) {
        let e = elems_from(&ids, &alleles);
        prop_assume!(e.len() > c);
        let d = odd_sums(&e, c + extra as usize);
        let mut want = e.clone();
        want.sort_unstable();
        match decode_block(&d, c, 0, 1) {
            BlockDecode::Lost => {}
            BlockDecode::Decoded(got) => prop_assert_eq!(got, want),
        }
    }
}

/// Deterministic stress for rule 2. With no verification syndrome, a block over
/// capacity is sometimes accepted with a wrong set: Berlekamp-Massey then returns
/// a random polynomial of degree c, which splits into distinct roots with
/// probability about 1/c!, and the 2-bit tag passes with probability 4^-c. That
/// is expected for PinSketch without spare syndromes, and is the reason the object
/// carries `extra` syndromes. With 1 extra syndrome a wrong set must also match a
/// further 64-bit power sum, so no false decode is expected in this many trials.
fn stress(extra: usize) -> (u32, u32) {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        cast::site_hash(state)
    };
    let (mut lost, mut wrong) = (0, 0);
    for trial in 0..3000usize {
        let c = 3 + trial % 8;
        let size = c + 1 + (trial / 8) % (3 * c);
        let e: Vec<u64> = (0..size)
            .map(|_| element(&Site { id: next() >> 4, allele: b'A' }))
            .collect();
        let d = odd_sums(&e, c + extra);
        match decode_block(&d, c, 0, 1) {
            BlockDecode::Lost => lost += 1,
            BlockDecode::Decoded(_) => wrong += 1,
        }
    }
    (lost, wrong)
}

#[test]
fn overflow_without_extra_syndromes_can_miscorrect() {
    let (_, wrong) = stress(0);
    eprintln!("extra = 0: {wrong} false decodes in 3000 over-capacity blocks");
    assert!(wrong > 0, "expected some false decodes with no verification syndrome");
}

#[test]
fn overflow_with_one_extra_syndrome_never_miscorrects() {
    let (lost, wrong) = stress(1);
    assert_eq!((lost, wrong), (3000, 0));
}

fn random_genome(seed: u64, len: usize) -> Vec<u8> {
    let mut s = seed;
    (0..len)
        .map(|_| {
            s = cast::site_hash(s.wrapping_add(0x9E37_79B9_7F4A_7C15));
            b"ACGT"[(s >> 62) as usize]
        })
        .collect()
}

fn truth(a: &Profile, b: &Profile) -> (BTreeMap<u64, u8>, BTreeMap<u64, u8>) {
    let ma = a.sites().iter().map(|s| (s.id, s.allele)).collect();
    let mb = b.sites().iter().map(|s| (s.id, s.allele)).collect();
    (ma, mb)
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn end_to_end_matches_full_profiles(
        seed in any::<u64>(),
        snps in proptest::collection::vec(0usize..40_000, 0..12),
        del_start in 0usize..30_000,
        del_len in 0usize..3_000,
        blocks in 1u32..200,
        capacity in 3u8..=10,
    ) {
        let g = random_genome(seed, 40_000);
        let mut h = g.clone();
        for &p in &snps {
            h[p] = match h[p] { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
        }
        let end = (del_start + del_len).min(h.len());
        for x in &mut h[del_start..end] { *x = b'N'; }
        let (pa, _) = profile_assembly(&[g], 31).unwrap();
        let (pb, _) = profile_assembly(&[h], 31).unwrap();
        let oa = SyndromeObject::from_profile(&pa, blocks, capacity, 2);
        let ob = SyndromeObject::from_profile(&pb, blocks, capacity, 2);
        let r = compare(&oa, &ob, capacity).unwrap();
        let r2 = compare(&ob, &oa, capacity).unwrap();
        prop_assert_eq!(&r, &r2);

        let (ma, mb) = truth(&pa, &pb);
        let decoded: BTreeSet<u32> = r.per_block.iter().enumerate()
            .filter(|(_, x)| x.is_some()).map(|(i, _)| i as u32).collect();
        let mut want_d = Vec::new();
        let mut want_n = 0u64;
        let mut want_one = 0u64;
        for (id, al) in &ma {
            if !decoded.contains(&block_of(*id, blocks)) { continue; }
            match mb.get(id) {
                Some(bl) => { want_n += 1; if bl != al { want_d.push(*id); } }
                None => want_one += 1,
            }
        }
        for id in mb.keys() {
            if decoded.contains(&block_of(*id, blocks)) && !ma.contains_key(id) { want_one += 1; }
        }
        prop_assert_eq!(&r.differing_sites, &want_d);
        prop_assert_eq!(r.d, want_d.len() as u64);
        prop_assert_eq!(r.n, want_n);
        prop_assert_eq!(r.one_sided, want_one);

        let s = compare(&oa, &oa, capacity).unwrap();
        prop_assert_eq!(s.d, 0);
        prop_assert_eq!(s.n, pa.sites().len() as u64);
        prop_assert_eq!(s.blocks_decoded, blocks);

        let bytes = oa.to_bytes();
        prop_assert_eq!(SyndromeObject::from_bytes(&bytes).unwrap(), oa.clone());
        let small = SyndromeObject::from_profile(&pa, blocks, 3, 1);
        prop_assert_eq!(oa.truncate(3, 1), small);
    }
}
