use cast::{distance, profile_assembly, Profile};
use partdist::{accessory, accessory_vs, all_ids, classify, split, subset_bytes, window_ids, PlasmidTable, TableBuilder, K};
use proptest::prelude::*;
use std::collections::BTreeSet;

fn profile(contigs: &[Vec<u8>]) -> Profile {
    profile_assembly(contigs, K).unwrap().0
}

fn reread(bytes: &[u8]) -> Profile {
    let dir = std::env::temp_dir().join(format!("partdist-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(format!("{}.castp", rand_name(bytes)));
    std::fs::write(&p, bytes).unwrap();
    let r = cast::read_profile(&p).unwrap();
    let _ = std::fs::remove_file(&p);
    r
}

fn rand_name(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    partdist::hex(&Sha256::digest(bytes))[..16].to_string()
}

fn seq(len: std::ops::Range<usize>) -> impl Strategy<Value = Vec<u8>> {
    prop::collection::vec(prop::sample::select(b"ACGT".to_vec()), len)
}

fn table(seqs: &[Vec<u8>], chunk: usize) -> PlasmidTable {
    let mut b = TableBuilder::new(chunk);
    for s in seqs {
        b.add(s);
    }
    b.finish("test", "test")
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    /// Every CAST profile site identifier is one of the window identifiers.
    #[test]
    fn ids_match_cast(s in seq(40..2000)) {
        let mut ids = Vec::new();
        window_ids(&s, &mut ids);
        let all: BTreeSet<u64> = ids.into_iter().collect();
        let p = profile(&[s]);
        for site in p.sites() {
            prop_assert!(all.contains(&site.id));
        }
    }

    /// Input order and chunk size do not change the table file.
    #[test]
    fn table_order_invariant(seqs in prop::collection::vec(seq(31..400), 1..8), chunk in 1usize..500) {
        let a = table(&seqs, chunk).to_bytes();
        let mut rev = seqs.clone();
        rev.reverse();
        let b = table(&rev, 1_000_000).to_bytes();
        prop_assert_eq!(&a, &b);
        prop_assert_eq!(PlasmidTable::from_bytes(&a).unwrap().to_bytes(), a);
    }

    /// The chromosomal and plasmid parts partition the profile, and the
    /// partitioned distances never exceed the whole.
    #[test]
    fn split_partitions(chrom in seq(2000..4000), plas in seq(500..1500), muts in prop::collection::vec((0usize..4000, 0u8..4), 0..12)) {
        let t = table(&[plas.clone()], 1000);
        let a = profile(&[chrom.clone(), plas.clone()]);
        let mut chrom_b = chrom.clone();
        let mut plas_b = plas.clone();
        for (i, b) in muts {
            if i < chrom_b.len() { chrom_b[i] = b"ACGT"[b as usize]; } else { let j = i % plas_b.len(); plas_b[j] = b"ACGT"[b as usize]; }
        }
        let b = profile(&[chrom_b, plas_b]);
        let (ca, cb) = (classify(&a, &t, 500).unwrap(), classify(&b, &t, 500).unwrap());
        // The plasmid contig of A is in the table, so it is classed plasmid.
        prop_assert!(ca.iter().any(|c| c.contig == 1 && c.plasmid) || ca.iter().all(|c| c.contig != 1));
        let (a_c, a_p) = split(&a, &ca);
        let (b_c, b_p) = split(&b, &cb);
        let (a_c, a_p, b_c, b_p) = (reread(&a_c), reread(&a_p), reread(&b_c), reread(&b_p));
        prop_assert_eq!(a_c.sites().len() + a_p.sites().len(), a.sites().len());
        let (dc, dp, df) = (distance(&a_c, &b_c).unwrap(), distance(&a_p, &b_p).unwrap(), distance(&a, &b).unwrap());
        prop_assert!(dc.d + dp.d <= df.d && dc.n + dp.n <= df.n);
        // Symmetry.
        prop_assert_eq!(distance(&b_c, &a_c).unwrap(), dc);
    }

    /// Keeping every site reproduces the profile exactly.
    #[test]
    fn subset_all_is_identity(s in seq(100..3000)) {
        let p = profile(&[s]);
        let q = reread(&subset_bytes(&p, |_| true));
        prop_assert_eq!(q.hash(), p.hash());
        prop_assert_eq!(q.positions(), p.positions());
    }

    /// Accessory content: zero against itself; an insertion is seen on one side only.
    #[test]
    fn accessory_insertion(base in seq(3000..5000), ins in seq(300..800), at in 100usize..2900) {
        let a = profile(&[base.clone()]);
        let mut with = base[..at].to_vec();
        with.extend_from_slice(&ins);
        with.extend_from_slice(&base[at..]);
        let b = profile(&[with]);
        prop_assert_eq!(accessory(&a, &a, &[], 100).chrom_run_sites, 0);
        let ab = accessory(&a, &b, &[], 100);
        let ba = accessory(&b, &a, &[], 100);
        prop_assert_eq!(ab.chrom_run_sites, 0);
        // The insertion plus the windows across its two junctions, less repeats.
        let got = ba.chrom_run_sites as i64;
        let want = ins.len() as i64 + 30;
        prop_assert!((got - want).abs() <= 40, "got {} want about {}", got, want);
    }

    /// A segment single-copy in A but duplicated in B drops out of B's profile,
    /// so the profile measure calls it accessory; the strict measure, which
    /// looks at every window of B's assembly, does not.
    #[test]
    fn strict_ignores_collapsed_repeat(base in seq(3000..5000), rep in seq(300..800), at in 100usize..2900) {
        let mut a_seq = base[..at].to_vec();
        a_seq.extend_from_slice(&rep);
        a_seq.extend_from_slice(&base[at..]);
        let mut b_seq = a_seq.clone();
        b_seq.extend_from_slice(&rep);
        let (a, b) = (profile(&[a_seq]), profile(&[b_seq.clone()]));
        let loose = accessory(&a, &b, &[], 100).chrom_run_sites as i64;
        prop_assert!(loose >= rep.len() as i64 - 70, "profile measure {} for a {} bp repeat", loose, rep.len());
        let strict = accessory_vs(&a, &all_ids([b_seq.as_slice()]), &[], 100);
        prop_assert_eq!(strict.chrom_run_sites, 0);
        // And with B's own profile ids the strict path equals the profile path.
        let ids: Vec<u64> = b.sites().iter().map(|s| s.id).collect();
        prop_assert_eq!(accessory_vs(&a, &ids, &[], 100).chrom_run_sites as i64, loose);
    }
}

#[test]
fn refuses_other_k() {
    let s: Vec<u8> = (0..400).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]).collect();
    let p = profile_assembly(&[s.clone()], 21).unwrap().0;
    let t = table(&[s], 1000);
    assert!(classify(&p, &t, 500).is_err());
}
