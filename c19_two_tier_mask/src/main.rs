//! `c19 eval`: the C19 two-tier mask test for one isolate of cast's nanopore study.
//!
//! Reads, from DIR: truth.fa, and for each arm A in {ont30, ill} present:
//! A.asm.fa (unmasked assembly), A.tiers.fa (from scripts/mask_tiers.py) and
//! A.truth.paf (minimap2 -c --cs -x asm5 truth.fa A.asm.fa).
//! Writes one TSV of per-arm rows and one of ONT 30x against Illumina rows.

use anyhow::{Context, Result};
use c19_two_tier::*;
use cast::io::read_assembly;
use clap::{Parser, Subcommand};
use std::collections::HashSet;
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Evaluate one isolate directory.
    Eval {
        #[arg(long)]
        iso: String,
        #[arg(long)]
        dir: PathBuf,
        #[arg(long)]
        arms_out: PathBuf,
        #[arg(long)]
        pairs_out: PathBuf,
        /// Append every truth collision (site id in truth at a locus its own
        /// assembly position does not align to) here.
        #[arg(long)]
        coll_out: PathBuf,
        /// Write headers (first isolate only).
        #[arg(long)]
        header: bool,
    },
}

/// Flank rules: label, tier set, largest flank tier kept, wildcard copy guard.
/// Tier sets: 0 tiers.fa, 1 tiers_sub.fa, 2/3/4 tiers_c2/c3/c4.fa (guard C at that
/// cluster threshold, scripts/tiers_guard.py), 5/6 tiers_s15/s20.fa (substitution threshold
/// 0.15 or 0.20, scripts/tiers_sub.py; post hoc rules 1t15 and 1t20, guard/README.md).
/// "0" is the current rule, "1" the pre-registered majority rule, "2" no flank mask,
/// "1s" the post-hoc substitution-strict majority rule. The guard rules ("1c", "1w",
/// "1g", "1g2", "1g4") are defined in guard/PREREG.md; "1g" is the primary one.
const FLANKS: [(&str, usize, u8, bool); 11] = [
    ("0", 0, 0, false),
    ("1", 0, 1, false),
    ("2", 0, 2, false),
    ("1s", 1, 1, false),
    ("1c", 3, 1, false),
    ("1w", 0, 1, true),
    ("1g", 3, 1, true),
    ("1g2", 2, 1, true),
    ("1g4", 4, 1, true),
    ("1t15", 5, 1, false),
    ("1t20", 6, 1, false),
];
const TIER_FILES: [&str; 7] = ["tiers", "tiers_sub", "tiers_c2", "tiers_c3", "tiers_c4", "tiers_s15", "tiers_s20"];
const ORDERS: [(Order, &str); 2] = [(Order::R0007, "r0007"), (Order::Masked, "masked")];

struct Arm {
    name: &'static str,
    raw: Vec<Vec<u8>>,
    tiers: Vec<Vec<u8>>,
    tsets: Vec<Vec<Vec<u8>>>,
    idx: WindowIndex,
    lift: Lift,
}

fn load_arm(dir: &Path, name: &'static str) -> Result<Option<Arm>> {
    let asm = dir.join(format!("{name}.asm.fa"));
    if !asm.exists() {
        return Ok(None);
    }
    let contigs = read_assembly(&asm)?;
    let tiers = read_assembly(&dir.join(format!("{name}.tiers.fa")))?;
    anyhow::ensure!(
        contigs.iter().zip(&tiers).all(|(a, b)| a.name == b.name),
        "{name}: tier contigs do not match the assembly"
    );
    let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
    let lens: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
    let paf = std::fs::read_to_string(dir.join(format!("{name}.truth.paf")))
        .with_context(|| format!("{name}.truth.paf"))?;
    let lift = Lift::from_paf(&paf, &names, &lens)?;
    let digits = |t: Vec<cast::io::Contig>| -> Vec<Vec<u8>> {
        t.into_iter().map(|c| c.seq.iter().map(|&x| x - b'0').collect()).collect()
    };
    let mut tsets = vec![digits(tiers)];
    for f in &TIER_FILES[1..] {
        let t = read_assembly(&dir.join(format!("{name}.{f}.fa")))?;
        anyhow::ensure!(
            contigs.iter().zip(&t).all(|(a, b)| a.name == b.name && a.seq.len() == b.seq.len()),
            "{name}.{f}: contigs do not match the assembly"
        );
        tsets.push(digits(t));
    }
    let raw: Vec<Vec<u8>> = contigs.into_iter().map(|c| c.seq).collect();
    let idx = WindowIndex::new(&raw);
    Ok(Some(Arm {
        name,
        raw,
        tiers: tsets[0].clone(),
        tsets,
        idx,
        lift,
    }))
}

fn main() -> Result<()> {
    let Cmd::Eval {
        iso,
        dir,
        arms_out,
        pairs_out,
        coll_out,
        header,
    } = Cli::parse().cmd;
    let mut fc = std::fs::OpenOptions::new().create(true).append(true).open(&coll_out)?;
    let truth_a = read_assembly(&dir.join("truth.fa"))?;
    let truth_names: Vec<String> = truth_a.iter().map(|c| c.name.clone()).collect();
    let truth_c: Vec<Vec<u8>> = truth_a.into_iter().map(|c| c.seq).collect();
    let zeros: Vec<Vec<u8>> = truth_c.iter().map(|s| vec![0u8; s.len()]).collect();
    let truth = two_tier_profile(&truth_c, &zeros, 0, Order::R0007)?;
    let arms: Vec<Arm> = ["ont30", "ill"]
        .into_iter()
        .filter_map(|a| load_arm(&dir, a).transpose())
        .collect::<Result<_>>()?;

    let mut fa = std::fs::OpenOptions::new().create(true).append(true).open(&arms_out)?;
    let mut fp = std::fs::OpenOptions::new().create(true).append(true).open(&pairs_out)?;
    if header {
        writeln!(fa, "iso\tarm\torder\tflank_rule\tbases\tmasked_bases\ttier1_bases\traw_sites\tsites\tlost_per_masked_base\trescued\ttruth_sites\tn_truth\td_truth\trecovery\tnew_disc_truth\tname_ok\tname_wrong\tname_unaligned\trescued_wrong\trescued_unaligned\tcollide_truth\tunver_truth\tcollide_other\tunver_other\trescued_collide_truth\trescued_unver_truth\trescued_collide_other\trescued_unver_other")?;
        writeln!(fc, "iso\tarm\torder\tflank_rule\tid\tcontig\toffset\tlifted\ttruth_home\tmin_dist\tname_class\trescued")?;
        writeln!(fp, "iso\torder\tflank_rule\tsites_ont30\tsites_ill\tn\td\tsym_diff\tsym_diff_cut\tjoint_truth\tjoint_frac\tnew_disc")?;
    }
    for (order, oname) in ORDERS {
        // profiles[arm][flank]
        let profiles: Vec<Vec<Vec<SiteRec>>> = arms
            .iter()
            .map(|a| {
                FLANKS
                    .iter()
                    .map(|&(_, ts, m, w)| {
                        let t = &a.tsets[ts];
                        let p = two_tier_profile(&a.raw, t, m, order)?;
                        Ok(if w { wildcard_guard(&p, &a.raw, t, &a.idx) } else { p })
                    })
                    .collect::<Result<_>>()
            })
            .collect::<Result<_>>()?;
        let raw_sites: Vec<usize> = arms
            .iter()
            .map(|a| two_tier_profile(&a.raw, &zeros_like(&a.tiers), 0, Order::R0007).map(|p| p.len()))
            .collect::<Result<_>>()?;
        for (ai, a) in arms.iter().enumerate() {
            let bases: usize = a.raw.iter().map(|s| s.len()).sum();
            let masked = a.tiers.iter().flatten().filter(|&&x| x != 0).count();
            let tier1 = a.tiers.iter().flatten().filter(|&&x| x == 1).count();
            let strict = &profiles[ai][0];
            let strict_ids: HashSet<u64> = strict.iter().map(|s| s.id).collect();
            let strict_disc: HashSet<u64> = discordant(strict, &truth).into_iter().collect();
            for (fi, &(f, _, _, _)) in FLANKS.iter().enumerate() {
                let p = &profiles[ai][fi];
                let other = arms
                    .iter()
                    .enumerate()
                    .find(|(j, _)| *j != ai)
                    .map(|(j, _)| &profiles[j][fi]);
                let c = compare(p, &truth);
                let new_disc = discordant(p, &truth)
                    .into_iter()
                    .filter(|id| !strict_disc.contains(id))
                    .count();
                let mut cls = [0u64; 3];
                let (mut rw, mut ru) = (0u64, 0u64);
                // [all, rescued] x [collide_truth, unver_truth, collide_other, unver_other]
                let mut col = [[0u64; 4]; 2];
                let mut rescued = 0u64;
                let oarm = arms.iter().enumerate().find(|(j, _)| *j != ai).map(|(_, x)| x);
                for s in p {
                    let k = a.lift.name_class(s.contig, s.offset);
                    cls[k as usize] += 1;
                    let is_rescued = !strict_ids.contains(&s.id);
                    rescued += is_rescued as u64;
                    if is_rescued {
                        rw += (k == 1) as u64;
                        ru += (k == 2) as u64;
                    }
                    let here = a.lift.loci(s.contig, s.offset);
                    let mut tally = |slot: usize| {
                        col[0][slot] += 1;
                        if is_rescued {
                            col[1][slot] += 1;
                        }
                    };
                    // Same identifier in truth: is it the same locus?
                    if let Ok(ti) = truth.binary_search_by_key(&s.id, |x| x.id) {
                        let t = &truth[ti];
                        let home = (truth_names[t.contig as usize].as_str(), t.offset);
                        match here.is_empty() {
                            true => tally(1),
                            false => {
                                if !here.contains(&home) {
                                    let (n, pos) = here[0];
                                    {
                                        // Nearest lifted locus on the home contig; -1 if none is on it.
                                        let md = here
                                            .iter()
                                            .filter(|x| x.0 == home.0)
                                            .map(|x| (x.1 as i64 - home.1 as i64).abs())
                                            .min()
                                            .unwrap_or(-1);
                                        writeln!(fc, "{iso}\t{}\t{oname}\t{f}\t{}\t{}\t{}\t{n}:{pos}\t{}:{}\t{md}\t{k}\t{is_rescued}", a.name, s.id, s.contig, s.offset, truth_names[t.contig as usize], t.offset)?;
                                    }
                                    tally(0)
                                }
                            }
                        }
                    }
                    // Same identifier in the other arm: do both lift to the same truth locus?
                    if let (Some(o), Some(oa)) = (other, oarm) {
                        if let Ok(oi) = o.binary_search_by_key(&s.id, |x| x.id) {
                            let there = oa.lift.loci(o[oi].contig, o[oi].offset);
                            if here.is_empty() || there.is_empty() {
                                tally(3)
                            } else if !here.iter().any(|x| there.contains(x)) {
                                tally(2)
                            }
                        }
                    }
                }
                writeln!(
                    fa,
                    "{iso}\t{}\t{oname}\t{f}\t{bases}\t{masked}\t{tier1}\t{}\t{}\t{:.3}\t{rescued}\t{}\t{}\t{}\t{:.4}\t{new_disc}\t{}\t{}\t{}\t{rw}\t{ru}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    a.name,
                    raw_sites[ai],
                    p.len(),
                    if masked > 0 { (raw_sites[ai] - p.len()) as f64 / masked as f64 } else { 0.0 },
                    truth.len(),
                    c.n,
                    c.d,
                    c.n as f64 / truth.len() as f64,
                    cls[0],
                    cls[1],
                    cls[2],
                    col[0][0], col[0][1], col[0][2], col[0][3],
                    col[1][0], col[1][1], col[1][2], col[1][3],
                )?;
            }
        }
        if arms.len() == 2 {
            let base = compare(&profiles[0][0], &profiles[1][0]);
            let base_disc: HashSet<u64> = discordant(&profiles[0][0], &profiles[1][0]).into_iter().collect();
            for (fi, &(f, _, _, _)) in FLANKS.iter().enumerate() {
                let (o, i) = (&profiles[0][fi], &profiles[1][fi]);
                let c = compare(o, i);
                let joint = truth
                    .iter()
                    .filter(|s| contains(o, s.id) && contains(i, s.id))
                    .count();
                let new_disc = discordant(o, i).into_iter().filter(|id| !base_disc.contains(id)).count();
                writeln!(
                    fp,
                    "{iso}\t{oname}\t{f}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{joint}\t{:.4}\t{new_disc}",
                    o.len(),
                    i.len(),
                    c.n,
                    c.d,
                    c.sym_diff,
                    1.0 - c.sym_diff as f64 / base.sym_diff as f64,
                    joint as f64 / truth.len() as f64,
                )?;
            }
        }
    }
    Ok(())
}

fn zeros_like(t: &[Vec<u8>]) -> Vec<Vec<u8>> {
    t.iter().map(|s| vec![0u8; s.len()]).collect()
}
