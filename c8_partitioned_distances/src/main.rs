use anyhow::{Context, Result};
use cast::{filtered_distance, read_profile, FilterParams, Profile};
use clap::{Parser, Subcommand};
use partdist::{accessory, accessory_vs, all_ids, classify, split, PlasmidTable, TableBuilder};
use std::collections::BTreeSet;
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

/// Candidate C8: CAST distances partitioned into chromosomal and plasmid sites,
/// with pairwise accessory content. PROPOSED, not in force.
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Build a plasmid site table from FASTA on standard input.
    ///
    /// Only records whose first header word is listed in --include are used
    /// (all records when --include is not given). Prints the table hash.
    TableBuild {
        #[arg(long)]
        include: Option<PathBuf>,
        #[arg(long)]
        label: String,
        /// Provenance text: source release, file checksum.
        #[arg(long)]
        source: String,
        /// Identifiers per sort chunk.
        #[arg(long, default_value_t = 400_000_000)]
        chunk: usize,
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Remove from TABLE every identifier in MINUS (for example a table of
    /// complete chromosomes), keeping TABLE's label. Prints the new hash.
    TableSubtract {
        table: PathBuf,
        minus: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Print a table's header, size and hash.
    TableInfo { table: PathBuf },
    /// Classify each profile's contigs and write its chromosomal and plasmid parts.
    ///
    /// Writes OUT_DIR/<name>.plas.castp and OUT_DIR/<name>.contigs.tsv (the
    /// chromosomal part is rebuilt from these by `pairs`, to save disk), where
    /// <name> is the profile file name without
    /// .castp. A contig is plasmid when at least --min-permille per thousand of
    /// its profile sites are in the table.
    Split {
        #[arg(long)]
        table: PathBuf,
        #[arg(long, default_value_t = 500)]
        min_permille: u64,
        #[arg(long)]
        out_dir: PathBuf,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        #[arg(required = true)]
        profiles: Vec<PathBuf>,
    },
    /// Partitioned distances for listed pairs.
    ///
    /// PAIRS: TSV with header, columns name_a, name_b. Full profiles are read
    /// from PROFILE_DIR/<name>.castp, parts and contig classes from SPLIT_DIR.
    /// Columns: d and n (CAST SPEC 3), F1-filtered d and n (SPEC 4 defaults),
    /// the same for the chromosomal parts, d and n of the plasmid parts, then
    /// accessory content in sites (about base pairs) in runs of at least
    /// --min-run absent sites, per direction and contig class.
    Pairs {
        #[arg(long)]
        pairs: PathBuf,
        #[arg(long)]
        profile_dir: PathBuf,
        #[arg(long)]
        split_dir: PathBuf,
        #[arg(long, default_value_t = 100)]
        min_run: u64,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
    /// Accessory content against the other genome's whole assembly: a site of A
    /// counts as absent only if no window of B's assembly, in any copy number,
    /// has its identifier. Needs the assemblies (`<name>.fna.gz` in --asm-dir),
    /// so it cannot be computed from published profiles alone. Same columns as
    /// the accessory part of `pairs`.
    AccessoryStrict {
        #[arg(long)]
        pairs: PathBuf,
        #[arg(long)]
        profile_dir: PathBuf,
        #[arg(long)]
        split_dir: PathBuf,
        #[arg(long)]
        asm_dir: PathBuf,
        #[arg(long, default_value_t = 100)]
        min_run: u64,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
}

/// Sequences of a gzipped FASTA, one Vec per record.
fn read_fasta_gz(p: &Path) -> Result<Vec<Vec<u8>>> {
    let f = std::fs::File::open(p).with_context(|| format!("{}", p.display()))?;
    let r = std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f));
    let mut out: Vec<Vec<u8>> = Vec::new();
    for line in r.split(b'\n') {
        let line = line?;
        let line = line.trim_ascii();
        if line.first() == Some(&b'>') {
            out.push(Vec::new());
        } else if let Some(s) = out.last_mut() {
            s.extend_from_slice(line);
        }
    }
    Ok(out)
}

fn read_pair_list(pairs: &Path) -> Result<Vec<(String, String)>> {
    Ok(std::fs::read_to_string(pairs)?
        .lines()
        .skip(1)
        .filter(|l| !l.is_empty())
        .map(|l| {
            let mut x = l.split('\t');
            (x.next().unwrap_or("").to_string(), x.next().unwrap_or("").to_string())
        })
        .collect())
}

fn stem(p: &Path) -> String {
    let f = p.file_name().unwrap_or_default().to_string_lossy();
    f.strip_suffix(".castp").unwrap_or(&f).to_string()
}

/// Run `f` on items in `threads` workers; results come back in input order.
fn par_map<T: Sync, R: Send>(items: &[T], threads: usize, f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let out: Vec<std::sync::Mutex<Option<R>>> = items.iter().map(|_| std::sync::Mutex::new(None)).collect();
    std::thread::scope(|s| {
        for _ in 0..threads.max(1) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= items.len() {
                    break;
                }
                let r = f(&items[i]);
                *out[i].lock().unwrap() = Some(r);
            });
        }
    });
    out.into_iter().map(|m| m.into_inner().unwrap().unwrap()).collect()
}

fn read_flags(path: &Path) -> Result<Vec<bool>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("{}", path.display()))?;
    let mut v = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.starts_with("contig")) {
        let x: Vec<&str> = line.split('\t').collect();
        let c: usize = x[0].parse()?;
        if v.len() <= c {
            v.resize(c + 1, false);
        }
        v[c] = x[3] == "plasmid";
    }
    Ok(v)
}

/// The chromosomal part of a profile, read back through `cast::read_profile`
/// from a temporary file (in /dev/shm when present), which is then removed.
fn chrom_part(p: &Profile, plasmid: &[bool]) -> Result<Profile> {
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let bytes = partdist::subset_bytes(p, |i| !plasmid.get(p.positions()[i].contig as usize).copied().unwrap_or(false));
    let dir = if Path::new("/dev/shm").is_dir() { PathBuf::from("/dev/shm") } else { std::env::temp_dir() };
    let n = N.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    let tmp = dir.join(format!("partdist-{}-{n}.castp", std::process::id()));
    std::fs::write(&tmp, bytes)?;
    let r = read_profile(&tmp);
    let _ = std::fs::remove_file(&tmp);
    Ok(r?)
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Command::TableBuild { include, label, source, chunk, output } => {
            let keep: Option<BTreeSet<String>> = match include {
                Some(p) => Some(std::fs::read_to_string(&p)?.split_whitespace().map(str::to_string).collect()),
                None => None,
            };
            let mut b = TableBuilder::new(chunk);
            let stdin = std::io::stdin().lock();
            let (mut seq, mut on) = (Vec::new(), false);
            for line in stdin.split(b'\n') {
                let line = line?;
                let line = line.trim_ascii();
                if line.first() == Some(&b'>') {
                    if on {
                        b.add(&seq);
                    }
                    seq.clear();
                    let name = String::from_utf8_lossy(&line[1..]);
                    let name = name.split_whitespace().next().unwrap_or("");
                    on = keep.as_ref().map_or(true, |k| k.contains(name));
                } else if on {
                    seq.extend_from_slice(line);
                }
            }
            if on {
                b.add(&seq);
            }
            let t = b.finish(&label, &source);
            let bytes = t.to_bytes();
            std::fs::write(&output, &bytes)?;
            println!("sequences\t{}\nsites\t{}\ntable_hash\t{}", t.header.sequences, t.len(), t.hash());
        }
        Command::TableSubtract { table, minus, output } => {
            let t = PlasmidTable::read(&table)?.subtract(&PlasmidTable::read(&minus)?)?;
            std::fs::write(&output, t.to_bytes())?;
            println!("sites\t{}\ntable_hash\t{}", t.len(), t.hash());
        }
        Command::TableInfo { table } => {
            let t = PlasmidTable::read(&table)?;
            let h = &t.header;
            println!(
                "spec_version\t{}\nk\t{}\nlabel\t{}\nsource\t{}\nsequences\t{}\nsites\t{}\ntable_hash\t{}",
                h.spec_version, h.k, h.label, h.source, h.sequences, t.len(), t.hash()
            );
        }
        Command::Split { table, min_permille, out_dir, threads, profiles } => {
            let t = PlasmidTable::read(&table)?;
            let th = t.hash();
            std::fs::create_dir_all(&out_dir)?;
            let res = par_map(&profiles, threads, |path| -> Result<String> {
                let p = read_profile(path)?;
                let cls = classify(&p, &t, min_permille)?;
                let (c, pl) = split(&p, &cls);
                let name = stem(path);
                drop(c);
                std::fs::write(out_dir.join(format!("{name}.plas.castp")), pl)?;
                let mut w = BufWriter::new(std::fs::File::create(out_dir.join(format!("{name}.contigs.tsv")))?);
                writeln!(w, "# table_hash\t{th}\n# min_permille\t{min_permille}\n# profile_hash\t{}", p.hash())?;
                writeln!(w, "contig\tsites\thits\tclass")?;
                let (mut ps, mut cs, mut pc) = (0u64, 0u64, 0u64);
                for k in &cls {
                    writeln!(w, "{}\t{}\t{}\t{}", k.contig, k.sites, k.hits, if k.plasmid { "plasmid" } else { "chromosome" })?;
                    if k.plasmid {
                        ps += k.sites;
                        pc += 1;
                    } else {
                        cs += k.sites;
                    }
                }
                Ok(format!("{name}\t{}\t{cs}\t{ps}\t{pc}", cls.len()))
            });
            println!("# table_hash\t{th}\n# min_permille\t{min_permille}");
            println!("name\tcontigs_with_sites\tchrom_sites\tplasmid_sites\tplasmid_contigs");
            for r in res {
                println!("{}", r?);
            }
        }
        Command::Pairs { pairs, profile_dir, split_dir, min_run, threads } => {
            let text = std::fs::read_to_string(&pairs)?;
            let list: Vec<(String, String)> = text
                .lines()
                .skip(1)
                .filter(|l| !l.is_empty())
                .map(|l| {
                    let mut x = l.split('\t');
                    (x.next().unwrap_or("").to_string(), x.next().unwrap_or("").to_string())
                })
                .collect();
            let params = FilterParams::default();
            let load = |dir: &Path, f: String| -> Result<Profile> {
                let p = dir.join(&f);
                read_profile(&p).with_context(|| format!("{}", p.display()))
            };
            let res = par_map(&list, threads, |(a, b)| -> Result<String> {
                let (pa, pb) = (load(&profile_dir, format!("{a}.castp"))?, load(&profile_dir, format!("{b}.castp"))?);
                let full = filtered_distance(&pa, &pb, &params)?;
                let fa = read_flags(&split_dir.join(format!("{a}.contigs.tsv")))?;
                let fb = read_flags(&split_dir.join(format!("{b}.contigs.tsv")))?;
                let (ca, cb) = (chrom_part(&pa, &fa)?, chrom_part(&pb, &fb)?);
                let chrom = filtered_distance(&ca, &cb, &params)?;
                drop((ca, cb));
                let (la, lb) = (load(&split_dir, format!("{a}.plas.castp"))?, load(&split_dir, format!("{b}.plas.castp"))?);
                let plas = cast::distance(&la, &lb)?;
                drop((la, lb));
                let xa = accessory(&pa, &pb, &fa, min_run);
                let xb = accessory(&pb, &pa, &fb, min_run);
                Ok(format!(
                    "{a}\t{b}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    full.unfiltered.d, full.unfiltered.n, full.filtered.d, full.filtered.n,
                    chrom.unfiltered.d, chrom.unfiltered.n, chrom.filtered.d, chrom.filtered.n,
                    plas.d, plas.n,
                    xa.chrom_run_sites, xa.plasmid_run_sites, xb.chrom_run_sites, xb.plasmid_run_sites,
                    xa.a_only_sites, xb.a_only_sites, xa.runs, xb.runs
                ))
            });
            let mut w = BufWriter::new(std::io::stdout().lock());
            writeln!(w, "# spec_version\t{}\n# min_run\t{min_run}", cast::SPEC_VERSION)?;
            writeln!(w, "a\tb\td\tn\td_f1\tn_f1\td_chrom\tn_chrom\td_chrom_f1\tn_chrom_f1\td_plas\tn_plas\tacc_a_chrom\tacc_a_plas\tacc_b_chrom\tacc_b_plas\ta_only_sites\tb_only_sites\truns_a\truns_b")?;
            for r in res {
                writeln!(w, "{}", r?)?;
            }
        }
        Command::AccessoryStrict { pairs, profile_dir, split_dir, asm_dir, min_run, threads } => {
            let list = read_pair_list(&pairs)?;
            let res = par_map(&list, threads, |(a, b)| -> Result<String> {
                let pa = read_profile(&profile_dir.join(format!("{a}.castp")))?;
                let pb = read_profile(&profile_dir.join(format!("{b}.castp")))?;
                let fa = read_flags(&split_dir.join(format!("{a}.contigs.tsv")))?;
                let fb = read_flags(&split_dir.join(format!("{b}.contigs.tsv")))?;
                let ids = |n: &str| -> Result<Vec<u64>> {
                    let s = read_fasta_gz(&asm_dir.join(format!("{n}.fna.gz")))?;
                    Ok(all_ids(s.iter().map(|x| x.as_slice())))
                };
                let xa = accessory_vs(&pa, &ids(b)?, &fa, min_run);
                let xb = accessory_vs(&pb, &ids(a)?, &fb, min_run);
                Ok(format!(
                    "{a}\t{b}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    xa.chrom_run_sites, xa.plasmid_run_sites, xb.chrom_run_sites, xb.plasmid_run_sites,
                    xa.a_only_sites, xb.a_only_sites, xa.runs, xb.runs
                ))
            });
            let mut w = BufWriter::new(std::io::stdout().lock());
            writeln!(w, "# spec_version\t{}\n# min_run\t{min_run}\n# presence\twhole assembly, any copy number", cast::SPEC_VERSION)?;
            writeln!(w, "a\tb\tacc_a_chrom\tacc_a_plas\tacc_b_chrom\tacc_b_plas\ta_only_sites\tb_only_sites\truns_a\truns_b")?;
            for r in res {
                writeln!(w, "{}", r?)?;
            }
        }
    }
    Ok(())
}
