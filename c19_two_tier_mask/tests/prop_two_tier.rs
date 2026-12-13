use c19_two_tier::*;
use cast::profile::profile_assembly;
use proptest::prelude::*;

fn genome() -> impl Strategy<Value = (Vec<Vec<u8>>, Vec<Vec<u8>>)> {
    // Short low-complexity contigs so repeats, palindromes and collisions occur.
    prop::collection::vec(
        prop::collection::vec((prop::sample::select(b"ACGT".to_vec()), 0u8..=2), 31..400),
        1..4,
    )
    .prop_map(|cs| {
        let mut seqs = Vec::new();
        let mut tiers = Vec::new();
        for c in cs {
            // tier 0 most of the time
            seqs.push(c.iter().map(|x| x.0).collect());
            tiers.push(c.iter().map(|x| if x.1 == 2 && x.0 == b'A' { 2 } else if x.1 == 1 && x.0 == b'C' { 1 } else { 0 }).collect());
        }
        (seqs, tiers)
    })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(200))]

    /// Masked order with flank_max 0 is exactly `cast profile` on the agreement-masked FASTA.
    #[test]
    fn masked_strict_equals_cast((s, t) in genome()) {
        let p = two_tier_profile(&s, &t, 0, Order::Masked).unwrap();
        let m: Vec<Vec<u8>> = s.iter().zip(&t).map(|(a, b)| a.iter().zip(b).map(|(&x, &y)| if y > 0 { b'N' } else { x }).collect()).collect();
        let (c, _) = profile_assembly(&m, K).unwrap();
        let a: Vec<(u64, u8)> = p.iter().map(|x| (x.id, x.allele)).collect();
        let b: Vec<(u64, u8)> = c.sites().iter().map(|x| (x.id, x.allele)).collect();
        prop_assert_eq!(a, b);
    }

    /// Record 0007 order: relaxing the flank rule only adds sites, never changes an allele.
    #[test]
    fn r0007_monotone((s, t) in genome()) {
        let p: Vec<Vec<SiteRec>> = (0..=2).map(|f| two_tier_profile(&s, &t, f, Order::R0007).unwrap()).collect();
        for w in p.windows(2) {
            for x in &w[0] { prop_assert!(w[1].contains(x)); }
        }
        let raw = two_tier_profile(&s, &vec_zero(&t), 0, Order::R0007).unwrap();
        for x in &p[2] { prop_assert!(raw.contains(x)); }
    }

    /// The middle base of every kept site is tier 0, under both orders and every flank rule.
    #[test]
    fn middle_always_strict((s, t) in genome(), f in 0u8..=2) {
        for o in [Order::R0007, Order::Masked] {
            for x in two_tier_profile(&s, &t, f, o).unwrap() {
                prop_assert_eq!(t[x.contig as usize][x.offset as usize], 0);
            }
        }
    }

    #[test]
    fn compare_symmetric_and_self((s, t) in genome(), (s2, t2) in genome()) {
        let a = two_tier_profile(&s, &t, 1, Order::R0007).unwrap();
        let b = two_tier_profile(&s2, &t2, 1, Order::R0007).unwrap();
        prop_assert_eq!(compare(&a, &b), compare(&b, &a));
        let c = compare(&a, &a);
        prop_assert_eq!((c.n, c.d, c.sym_diff), (a.len() as u64, 0, 0));
    }

    #[test]
    fn deterministic((s, t) in genome(), f in 0u8..=2) {
        prop_assert_eq!(two_tier_profile(&s, &t, f, Order::Masked).unwrap(), two_tier_profile(&s, &t, f, Order::Masked).unwrap());
    }
}

fn vec_zero(t: &[Vec<u8>]) -> Vec<Vec<u8>> { t.iter().map(|x| vec![0; x.len()]).collect() }

#[test]
fn lift_classes() {
    // 60-base query aligned forward to target at 100: one mismatch at query 10, a 1-base
    // insertion at query 40.
    let paf = "q\t61\t0\t61\t+\tt\t500\t100\t160\t59\t61\t60\ttp:A:P\tcs:Z::10*ag:29+c:20";
    let l = Lift::from_paf(paf, &["q".to_string()], &[61]).unwrap();
    assert_eq!(l.name_class(0, 25), 1); // window 10..=40 holds the mismatch at 10 in a flank
    assert_eq!(l.name_class(0, 26), 1); // window 11..=41 holds the insertion at 40
    assert_eq!(l.name_class(0, 15), 1); // window 0..=30 holds mismatch 10
    // reverse strand: cs walks the query backwards
    let paf = "q\t40\t0\t40\t-\tt\t500\t0\t40\t40\t40\t60\ttp:A:P\tcs:Z::40";
    let l = Lift::from_paf(paf, &["q".to_string()], &[40]).unwrap();
    assert_eq!(l.name_class(0, 20), 0);
    // mismatch at the middle base only is still a correct name
    let paf = "q\t31\t0\t31\t+\tt\t500\t0\t31\t30\t31\t60\ttp:A:P\tcs:Z::15*ag:15";
    let l = Lift::from_paf(paf, &["q".to_string()], &[31]).unwrap();
    assert_eq!(l.name_class(0, 15), 0);
    // unaligned
    let paf = "q\t40\t0\t20\t+\tt\t500\t0\t20\t20\t20\t60\ttp:A:P\tcs:Z::20";
    let l = Lift::from_paf(paf, &["q".to_string()], &[40]).unwrap();
    assert_eq!(l.name_class(0, 20), 2);
}

#[test]
fn wildcard_guard_drops_paralog_named_site() {
    use c19_two_tier::*;
    // Random 400 bp contig; copy 61 bp (window around offset 100) to offset 300 with one
    // flank base changed. The site at 100 is single copy as spelled, but its tier 1 flank
    // base makes it match the copy, so guard W must drop it. A control site with a tier 1
    // flank base and no copy must stay.
    let mut x: u64 = 7;
    let mut seq: Vec<u8> = (0..400)
        .map(|_| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect();
    let block: Vec<u8> = seq[70..131].to_vec();
    seq[270..331].copy_from_slice(&block);
    let alt = |b: u8| if b == b'A' { b'C' } else { b'A' };
    seq[305] = alt(seq[305]); // differs from offset 105 (a flank base of the site at 100)
    let raw = vec![seq];
    let mut tiers = vec![vec![0u8; 400]];
    tiers[0][105] = 1; // paralog-differing flank base is tier 1
    tiers[0][205] = 1; // control
    let idx = WindowIndex::new(&raw);
    let sites = vec![
        SiteRec { id: 1, allele: raw[0][100], contig: 0, offset: 100 },
        SiteRec { id: 2, allele: raw[0][200], contig: 0, offset: 200 },
    ];
    let kept = wildcard_guard(&sites, &raw, &tiers, &idx);
    assert_eq!(kept.iter().map(|s| s.offset).collect::<Vec<_>>(), vec![200]);
}
