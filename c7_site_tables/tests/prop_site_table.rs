//! Invariants of site tables and d_stable.
use cast::Profile;
use proptest::prelude::*;
use sitetab::site_table::GuideParams;
use sitetab::{SiteTable, StableRule, TableBuilder};

fn profile(seq: &[u8], k: usize) -> Profile {
    cast::profile_assembly(&[seq.to_vec()], k).unwrap().0
}

/// A random base sequence and point-mutated copies of it.
fn family() -> impl Strategy<Value = (Vec<u8>, Vec<Vec<u8>>)> {
    (prop::collection::vec(prop::sample::select(b"ACGT".to_vec()), 400..1200)).prop_flat_map(
        |base| {
            let len = base.len();
            let muts = prop::collection::vec(
                prop::collection::vec((0..len, prop::sample::select(b"ACGT".to_vec())), 0..6),
                3..7,
            );
            (Just(base), muts).prop_map(|(base, muts)| {
                let copies = muts
                    .into_iter()
                    .map(|m| {
                        let mut s = base.clone();
                        for (i, b) in m {
                            s[i] = b;
                        }
                        s
                    })
                    .collect();
                (base, copies)
            })
        },
    )
}

fn build(ps: &[Profile], pct: u8, minor: u16, keep: bool) -> SiteTable {
    let mut b = TableBuilder::new();
    for p in ps {
        b.add(p).unwrap();
    }
    b.finish("Test species", "test-1", pct, minor, keep)
        .unwrap()
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    /// Panel order does not change the table file.
    #[test]
    fn order_invariant((_base, copies) in family()) {
        let ps: Vec<Profile> = copies.iter().map(|s| profile(s, 31)).collect();
        let mut hashes: Vec<String> = ps.iter().map(|p| p.hash()).collect();
        hashes.sort();
        prop_assume!(hashes.windows(2).all(|w| w[0] != w[1]));
        let a = build(&ps, 50, 0, false);
        let mut rev = ps.clone();
        rev.reverse();
        let b = build(&rev, 50, 0, false);
        prop_assert_eq!(a.to_bytes(), b.to_bytes());
    }

    /// Write then read gives the same table and hash.
    #[test]
    fn round_trip((_base, copies) in family(), keep in any::<bool>(), minor in 0u16..3) {
        let ps: Vec<Profile> = copies.iter().map(|s| profile(s, 31)).collect();
        let mut hs: Vec<String> = ps.iter().map(|p| p.hash()).collect();
        hs.sort();
        prop_assume!(hs.windows(2).all(|w| w[0] != w[1]));
        let t = build(&ps, 50, minor, keep);
        let dir = std::env::temp_dir().join(format!("sitetab-{}-{}", std::process::id(), t.hash()));
        let h = t.write(&dir).unwrap();
        let (r, h2) = SiteTable::read(&dir).unwrap();
        std::fs::remove_file(&dir).ok();
        prop_assert_eq!(&h, &h2);
        prop_assert_eq!(h, t.hash());
        prop_assert_eq!(r, t);
    }

    /// d_stable is symmetric, zero to self, and never exceeds d; n_stable never
    /// exceeds n. A table that keeps unseen sites and marks nothing polymorphic
    /// gives d and n exactly.
    #[test]
    fn bounds((base, copies) in family(), minor in 0u16..3, keep in any::<bool>()) {
        let ps: Vec<Profile> = copies.iter().map(|s| profile(s, 31)).collect();
        let mut hs: Vec<String> = ps.iter().map(|p| p.hash()).collect();
        hs.sort();
        prop_assume!(hs.windows(2).all(|w| w[0] != w[1]));
        let t = build(&ps, 50, minor, keep);
        let x = profile(&base, 31);
        for p in &ps {
            let ab = t.stable_distance(&x, p, &t.rule).unwrap();
            let ba = t.stable_distance(p, &x, &t.rule).unwrap();
            prop_assert_eq!(ab, ba);
            prop_assert_eq!(t.stable_distance(p, p, &t.rule).unwrap().d, 0);
            let plain = cast::distance(&x, p).unwrap();
            prop_assert!(ab.d <= plain.d && ab.n <= plain.n);
            let all = StableRule { min_presence: u16::MAX, max_minor: 0, keep_unseen: true };
            let s = t.stable_distance(&x, p, &all).unwrap();
            prop_assert_eq!((s.d, s.n), (plain.d, plain.n));
            // Table-guided mask: symmetric, never above d and n, and with
            // min_run above any possible run it equals plain d and n.
            for g in [
                GuideParams { min_minor: 1, gap: 50, min_run: 2, margin: 0 },
                GuideParams { min_minor: 1, gap: 300, min_run: 2, margin: 20 },
            ] {
                let ab = t.guided_distance(&x, p, &g).unwrap();
                let ba = t.guided_distance(p, &x, &g).unwrap();
                prop_assert_eq!((ab.d, ab.n), (ba.d, ba.n));
                prop_assert!(ab.d <= plain.d && ab.n <= plain.n);
                prop_assert_eq!(t.guided_distance(p, p, &g).unwrap().d, 0);
                let never = GuideParams { min_run: u32::MAX, ..g };
                let z = t.guided_distance(&x, p, &never).unwrap();
                prop_assert_eq!((z.d, z.n), (plain.d, plain.n));
            }
        }
    }
}

#[test]
fn refuses_other_k() {
    let s: Vec<u8> = (0..600u32)
        .map(|i| b"ACGT"[((i * 7 + i / 3) % 4) as usize])
        .collect();
    let mut s2 = s.clone();
    s2[300] = if s2[300] == b'A' { b'C' } else { b'A' };
    let t = build(&[profile(&s, 31), profile(&s2, 31)], 50, 0, false);
    let p21 = profile(&s, 21);
    assert!(t.stable_distance(&p21, &p21, &t.rule).is_err());
}

#[test]
fn refuses_duplicate_panel_profile() {
    let s: Vec<u8> = (0..600u32)
        .map(|i| b"ACGT"[((i * 7 + i / 3) % 4) as usize])
        .collect();
    let p = profile(&s, 31);
    let mut b = TableBuilder::new();
    b.add(&p).unwrap();
    b.add(&p).unwrap();
    assert!(b.finish("x", "y", 50, 0, false).is_err());
}

#[test]
fn polymorphic_site_is_dropped() {
    // Panel: three copies; one carries a different base at position 400, so that
    // site is polymorphic (minor 1) and is dropped under max_minor 0.
    let mut x: u64 = 20261212;
    let s: Vec<u8> = (0..800)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 62) as usize]
        })
        .collect();
    let mut m = s.clone();
    m[400] = if m[400] == b'A' { b'C' } else { b'A' };
    let panel = [profile(&s, 31), profile(&m, 31), {
        let mut o = s.clone();
        o[100] = if o[100] == b'G' { b'T' } else { b'G' };
        profile(&o, 31)
    }];
    let t = build(&panel, 50, 0, false);
    let plain = cast::distance(&panel[0], &panel[1]).unwrap();
    let st = t.stable_distance(&panel[0], &panel[1], &t.rule).unwrap();
    assert_eq!(plain.d, 1);
    assert_eq!(st.d, 0);
    let lax = StableRule {
        max_minor: 1,
        ..t.rule
    };
    assert_eq!(t.stable_distance(&panel[0], &panel[1], &lax).unwrap().d, 1);
}

#[test]
fn guided_keeps_isolated_and_masks_runs() {
    let mut x: u64 = 7;
    let s: Vec<u8> = (0..3000)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 62) as usize]
        })
        .collect();
    let flip = |v: &mut Vec<u8>, i: usize| v[i] = if v[i] == b'A' { b'C' } else { b'A' };
    // Panel: the base, plus a donor that differs at 4 close positions (an
    // "import" region, making those sites polymorphic) and at one far position.
    let mut donor = s.clone();
    for i in [1000, 1100, 1200, 1300, 2500] {
        flip(&mut donor, i);
    }
    let panel = [profile(&s, 31), profile(&donor, 31)];
    let t = build(&panel, 50, 0, false);
    // Query: the base with the 4-site import and one isolated change at 2500.
    let mut q = s.clone();
    for i in [1000, 1100, 1200, 1300, 2500] {
        flip(&mut q, i);
    }
    let plain = cast::distance(&panel[0], &profile(&q, 31)).unwrap();
    assert_eq!(plain.d, 5);
    let g = GuideParams {
        min_minor: 1,
        gap: 150,
        min_run: 2,
        margin: 0,
    };
    let r = t.guided_distance(&panel[0], &profile(&q, 31), &g).unwrap();
    assert_eq!(r.d, 1, "the isolated difference stays, the run is masked");
    assert_eq!(r.regions, 2, "one region in each order");
}
