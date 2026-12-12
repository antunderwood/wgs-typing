//! c3-syndrome: build, decode and evaluate blockwise syndrome objects.
//! Study code for candidate C3 (revised). Not part of the CAST specification.

use anyhow::{ensure, Result};
use c3_syndrome::{block_of, compare, SyndromeObject};
use clap::{Parser, Subcommand};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Build the object of one CAST profile. Prints the file size in bytes.
    Build {
        profile: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
        /// Number of blocks (site_hash(id) mod blocks).
        #[arg(long, default_value_t = 1000)]
        blocks: u32,
        /// Capacity c: most differing elements a block can return.
        #[arg(long, default_value_t = 10)]
        capacity: u8,
        /// Extra power sums, used only to check a decode.
        #[arg(long, default_value_t = 2)]
        extra: u8,
    },
    /// Decode two objects. TSV on stdout: blocks, blocks_decoded, d, n, one_sided.
    /// d and n cover decoded blocks only.
    Dist {
        a: PathBuf,
        b: PathBuf,
        /// Capacity to decode with; must leave at least 1 syndrome to check.
        #[arg(long)]
        capacity: Option<u8>,
    },
    /// For two profiles: build objects at every block count and capacity, decode
    /// them, and compare with the full profiles. One TSV row per setting.
    Eval {
        a: PathBuf,
        b: PathBuf,
        #[arg(long, value_delimiter = ',', default_value = "1000")]
        blocks: Vec<u32>,
        #[arg(long, value_delimiter = ',', default_value = "3,5,10")]
        capacity: Vec<u8>,
        #[arg(long, default_value_t = 2)]
        extra: u8,
        /// Labels written in the first two columns.
        #[arg(long, default_value = "A")]
        label_a: String,
        #[arg(long, default_value = "B")]
        label_b: String,
        /// Study filter: keep only sites whose longest flank homopolymer is
        /// below this (0 keeps all). A property of the identifier alone.
        #[arg(long, default_value_t = 0)]
        max_hp_below: u32,
        /// Record 0007 order: profile of A's unmasked assembly. A site of A is kept
        /// only if its identifier is single-copy there too.
        #[arg(long)]
        single_copy_a: Option<PathBuf>,
        /// As --single-copy-a, for B.
        #[arg(long)]
        single_copy_b: Option<PathBuf>,
        /// Omit the header line.
        #[arg(long)]
        no_header: bool,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let stdout = std::io::stdout();
    let mut out = stdout.lock();
    match cli.command {
        Command::Build { profile, output, blocks, capacity, extra } => {
            ensure!(blocks >= 1, "--blocks must be 1 or more");
            ensure!(extra >= 1, "--extra must be 1 or more: with none, a block over capacity can decode to a wrong set");
            ensure!((capacity as u32 + extra as u32) <= 64, "capacity + extra must be at most 64");
            let p = cast::read_profile(&profile)?;
            let o = SyndromeObject::from_profile(&p, blocks, capacity, extra);
            o.write(&output)?;
            writeln!(out, "bytes\t{}", o.to_bytes().len())?;
        }
        Command::Dist { a, b, capacity } => {
            let oa = SyndromeObject::read(&a)?;
            let ob = SyndromeObject::read(&b)?;
            let c = capacity.unwrap_or(oa.capacity);
            ensure!((c as u32) < oa.capacity as u32 + oa.extra as u32, "capacity leaves no syndrome to check the decode");
            let r = compare(&oa, &ob, c)?;
            writeln!(out, "blocks\tblocks_decoded\td\tn\tone_sided")?;
            writeln!(out, "{}\t{}\t{}\t{}\t{}", r.blocks, r.blocks_decoded, r.d, r.n, r.one_sided)?;
        }
        Command::Eval { a, b, blocks, capacity, extra, label_a, label_b, max_hp_below, single_copy_a, single_copy_b, no_header } => {
            ensure!(extra >= 1, "--extra must be 1 or more");
            let pa = cast::read_profile(&a)?;
            let pb = cast::read_profile(&b)?;
            cast::distance(&pa, &pb)?; // refuses mismatched versions
            let keep = |s: &&cast::Site| max_hp_below == 0 || c3_syndrome::max_flank_homopolymer(s.id) < max_hp_below;
            let sc = |f: &Option<PathBuf>| -> Result<Option<std::collections::HashSet<u64>>> {
                Ok(match f {
                    Some(f) => Some(cast::read_profile(f)?.sites().iter().map(|s| s.id).collect()),
                    None => None,
                })
            };
            let (sca, scb) = (sc(&single_copy_a)?, sc(&single_copy_b)?);
            let rule0007 = sca.is_some() || scb.is_some();
            let sa: Vec<cast::Site> = pa.sites().iter().filter(keep)
                .filter(|s| sca.as_ref().is_none_or(|h| h.contains(&s.id))).copied().collect();
            let sb: Vec<cast::Site> = pb.sites().iter().filter(keep)
                .filter(|s| scb.as_ref().is_none_or(|h| h.contains(&s.id))).copied().collect();
            // Full-profile truth: one-sided site ids, differing ids, shared ids.
            let (mut i, mut j) = (0, 0);
            let (mut diff_ids, mut one_sided_ids, mut shared_ids) = (Vec::new(), Vec::new(), Vec::new());
            while i < sa.len() || j < sb.len() {
                if j == sb.len() || (i < sa.len() && sa[i].id < sb[j].id) {
                    one_sided_ids.push(sa[i].id);
                    i += 1;
                } else if i == sa.len() || sb[j].id < sa[i].id {
                    one_sided_ids.push(sb[j].id);
                    j += 1;
                } else {
                    shared_ids.push(sa[i].id);
                    if sa[i].allele != sb[j].allele {
                        diff_ids.push(sa[i].id);
                    }
                    i += 1;
                    j += 1;
                }
            }
            if !no_header {
                writeln!(out, "a\tb\trule0007\tmax_hp_below\tsites_a\tsites_b\tblocks\tcapacity\textra\tbytes\tsym_diff\tblocks_decoded\tfrac_lost\td_full\tn_full\td_decoded\tn_decoded\td_truth_in_decoded\tn_truth_in_decoded\texact_in_decoded\tmax_block_sym_diff")?;
            }
            let maxc = *capacity.iter().max().unwrap();
            for &bl in &blocks {
                let big_a = SyndromeObject::from_sites(&pa, &sa, bl, maxc, extra);
                let big_b = SyndromeObject::from_sites(&pb, &sb, bl, maxc, extra);
                let mut per_block = vec![0u64; bl as usize];
                for &id in &one_sided_ids {
                    per_block[block_of(id, bl) as usize] += 1;
                }
                for &id in &diff_ids {
                    per_block[block_of(id, bl) as usize] += 2;
                }
                let max_block = per_block.iter().max().copied().unwrap_or(0);
                for &c in &capacity {
                    let oa = big_a.truncate(c, extra);
                    let ob = big_b.truncate(c, extra);
                    let r = compare(&oa, &ob, c)?;
                    let dec: Vec<bool> = r.per_block.iter().map(|x| x.is_some()).collect();
                    let want: Vec<u64> = diff_ids.iter().copied().filter(|&id| dec[block_of(id, bl) as usize]).collect();
                    let n_truth = shared_ids.iter().filter(|&&id| dec[block_of(id, bl) as usize]).count() as u64;
                    let exact = r.differing_sites == want && r.n == n_truth;
                    writeln!(
                        out,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        label_a, label_b, rule0007, max_hp_below, sa.len(), sb.len(), bl, c, extra, oa.to_bytes().len(),
                        one_sided_ids.len() + 2 * diff_ids.len(), r.blocks_decoded,
                        1.0 - r.blocks_decoded as f64 / bl as f64, diff_ids.len(), shared_ids.len(), r.d, r.n,
                        want.len(), n_truth, exact, max_block
                    )?;
                }
            }
        }
    }
    Ok(())
}
