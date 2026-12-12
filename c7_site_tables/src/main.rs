use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use sitetab::{SiteTable, StableRule, TableBuilder};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Candidate C7: versioned, hashed per-species site property tables for CAST
/// profiles. PROPOSED, not in force.
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Build a site table from a frozen panel of CAST profiles of one species.
    ///
    /// For every site in at least 2 panel profiles, stores how many profiles
    /// carry it and how many carry each allele. Stable rule: presence in at least
    /// --min-presence-pct percent of the panel (rounded up, at least 2) and at
    /// most --max-minor profiles carrying a non-majority allele. Prints the table
    /// hash (SHA-256 of the file). Panel order does not change the file.
    Build {
        /// File with one profile path per line.
        #[arg(long)]
        list: PathBuf,
        /// Species, free text (for example "Campylobacter jejuni").
        #[arg(long)]
        species: String,
        /// Table version label (for example campy-a-2026-12-12).
        #[arg(long)]
        label: String,
        #[arg(long, default_value_t = 50)]
        min_presence_pct: u8,
        #[arg(long, default_value_t = 0)]
        max_minor: u16,
        /// Shared sites the table cannot judge (absent, or below the presence
        /// floor): drop (default) or keep.
        #[arg(long, default_value = "drop")]
        unseen: String,
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Print a table's header and site counts.
    Info { table: PathBuf },
    /// d and n, F1-filtered d and n (CAST SPEC 4 defaults), and d_stable and
    /// n_stable under the table's own rule, for every pair of the given profiles.
    Dist {
        #[arg(long)]
        table: PathBuf,
        #[arg(required = true, num_args = 2..)]
        profiles: Vec<PathBuf>,
    },
    /// Study only: d_stable and n_stable under a grid of rules for listed pairs.
    ///
    /// PAIRS is a TSV with header and columns pair_id, profile_a, profile_b.
    /// Rules are PCT:MINOR[:keep] (for example 50:0,50:4,10:2:keep), or
    /// tg:MINMINOR:GAP:MINRUN:MARGIN for the table-guided import mask
    /// (`GuideParams`); its d and n go in the d_stable and n_stable columns. Output, long form:
    /// pair_id, table, rule, d, n, d_filtered, n_filtered, d_stable, n_stable.
    Study {
        #[arg(long, required = true, num_args = 1..)]
        table: Vec<PathBuf>,
        #[arg(long)]
        pairs: PathBuf,
        #[arg(long, value_delimiter = ',', required = true)]
        rules: Vec<String>,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
}

enum Rule {
    Stable(StableRule),
    Guided(sitetab::site_table::GuideParams),
}

/// `tg:MINMINOR:GAP:MINRUN:MARGIN` for the table-guided mask, else a stable rule.
fn parse_any(s: &str, panel: usize) -> Result<Rule> {
    if let Some(r) = s.strip_prefix("tg:") {
        let f: Vec<&str> = r.split(':').collect();
        if f.len() != 4 {
            bail!("guided rule must be tg:MINMINOR:GAP:MINRUN:MARGIN");
        }
        return Ok(Rule::Guided(sitetab::site_table::GuideParams {
            min_minor: f[0].parse()?,
            gap: f[1].parse()?,
            min_run: f[2].parse()?,
            margin: f[3].parse()?,
        }));
    }
    Ok(Rule::Stable(parse_rule(s, panel)?))
}

fn parse_rule(s: &str, panel: usize) -> Result<StableRule> {
    let f: Vec<&str> = s.split(':').collect();
    let keep = match f.get(2) {
        None | Some(&"drop") => false,
        Some(&"keep") => true,
        _ => bail!("rule must be PCT:MINOR or PCT:MINOR:keep"),
    };
    if f.len() < 2 || f.len() > 3 {
        bail!("rule must be PCT:MINOR or PCT:MINOR:keep");
    }
    Ok(StableRule::from_percent(
        f[0].parse()?,
        panel,
        f[1].parse()?,
        keep,
    )?)
}

fn main() -> Result<()> {
    let mut out = BufWriter::new(std::io::stdout().lock());
    match Cli::parse().command {
        Command::Build {
            list,
            species,
            label,
            min_presence_pct,
            max_minor,
            unseen,
            output,
        } => {
            let keep = match unseen.as_str() {
                "keep" => true,
                "drop" => false,
                _ => bail!("--unseen must be keep or drop"),
            };
            let paths = std::fs::read_to_string(&list)
                .with_context(|| format!("reading {}", list.display()))?;
            let mut b = TableBuilder::new();
            for p in paths.lines().map(str::trim).filter(|l| !l.is_empty()) {
                let prof = cast::read_profile(Path::new(p))?;
                b.add(&prof).with_context(|| format!("adding {p}"))?;
            }
            let t = b.finish(&species, &label, min_presence_pct, max_minor, keep)?;
            let h = t.write(&output)?;
            writeln!(out, "site_table\t{h}")?;
            writeln!(out, "panel_size\t{}", t.panel.len())?;
            writeln!(out, "min_presence\t{}", t.rule.min_presence)?;
            writeln!(out, "max_minor\t{}", t.rule.max_minor)?;
            writeln!(
                out,
                "unseen\t{}",
                if t.rule.keep_unseen { "keep" } else { "drop" }
            )?;
            writeln!(out, "sites\t{}", t.records.len())?;
            writeln!(out, "stable_sites\t{}", t.stable_count(&t.rule))?;
        }
        Command::Info { table } => {
            let (t, h) = SiteTable::read(&table)?;
            writeln!(out, "site_table\t{h}")?;
            writeln!(out, "spec_version\t{}", t.spec_version)?;
            writeln!(out, "k\t{}", t.k)?;
            writeln!(out, "species\t{}", t.species)?;
            writeln!(out, "label\t{}", t.label)?;
            writeln!(out, "panel_size\t{}", t.panel.len())?;
            writeln!(out, "min_presence\t{}", t.rule.min_presence)?;
            writeln!(out, "max_minor\t{}", t.rule.max_minor)?;
            writeln!(
                out,
                "unseen\t{}",
                if t.rule.keep_unseen { "keep" } else { "drop" }
            )?;
            writeln!(out, "sites\t{}", t.records.len())?;
            writeln!(out, "stable_sites\t{}", t.stable_count(&t.rule))?;
        }
        Command::Dist { table, profiles } => {
            let (t, th) = SiteTable::read(&table)?;
            let loaded = profiles
                .iter()
                .map(|p| cast::read_profile(p).map(|x| (x.hash(), x)))
                .collect::<Result<Vec<_>, _>>()?;
            for (i, (_, p)) in loaded.iter().enumerate() {
                t.stable_distance(p, p, &t.rule)
                    .with_context(|| format!("site table and {}", profiles[i].display()))?;
            }
            let fp = cast::FilterParams::default();
            writeln!(
                out,
                "spec_version\tsite_table\ta_hash\tb_hash\td\tn\td_filtered\tn_filtered\td_stable\tn_stable"
            )?;
            for i in 0..loaded.len() {
                for j in i + 1..loaded.len() {
                    let ((ha, a), (hb, b)) = (&loaded[i], &loaded[j]);
                    let f = cast::filtered_distance(a, b, &fp)?;
                    let s = t.stable_distance(a, b, &t.rule)?;
                    writeln!(
                        out,
                        "{}\t{th}\t{ha}\t{hb}\t{}\t{}\t{}\t{}\t{}\t{}",
                        a.spec_version(),
                        f.unfiltered.d,
                        f.unfiltered.n,
                        f.filtered.d,
                        f.filtered.n,
                        s.d,
                        s.n
                    )?;
                }
            }
        }
        Command::Study {
            table,
            pairs,
            rules,
            threads,
        } => {
            let tables = table
                .iter()
                .map(|p| {
                    SiteTable::read(p).map(|(t, _)| {
                        let label = t.label.clone();
                        (t, label)
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            let mut grid = Vec::new();
            for (t, label) in &tables {
                for r in &rules {
                    grid.push((t, label.clone(), r.clone(), parse_any(r, t.panel.len())?));
                }
            }
            let text = std::fs::read_to_string(&pairs)?;
            let rows: Vec<Vec<String>> = text
                .lines()
                .skip(1)
                .filter(|l| !l.trim().is_empty())
                .map(|l| l.split('\t').map(str::to_string).collect())
                .collect();
            if rows.iter().any(|r| r.len() < 3) {
                bail!("pairs file needs columns pair_id, profile_a, profile_b");
            }
            let fp = cast::FilterParams::default();
            let threads = threads.max(1);
            let results: Vec<Result<String>> = std::thread::scope(|s| {
                let handles: Vec<_> = (0..threads)
                    .map(|w| {
                        let (rows, grid) = (&rows, &grid);
                        s.spawn(move || {
                            let mut res = Vec::new();
                            for (i, r) in rows.iter().enumerate().filter(|(i, _)| i % threads == w)
                            {
                                let one = || -> Result<String> {
                                    let a = cast::read_profile(Path::new(&r[1]))?;
                                    let b = cast::read_profile(Path::new(&r[2]))?;
                                    let f = cast::filtered_distance(&a, &b, &fp)?;
                                    let mut o = String::new();
                                    for (t, label, rs, rule) in grid {
                                        let st = match rule {
                                            Rule::Stable(r) => t.stable_distance(&a, &b, r)?,
                                            Rule::Guided(g) => {
                                                let x = t.guided_distance(&a, &b, g)?;
                                                sitetab::StableComparison { d: x.d, n: x.n }
                                            }
                                        };
                                        o.push_str(&format!(
                                            "{}\t{label}\t{rs}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                                            r[0],
                                            f.unfiltered.d,
                                            f.unfiltered.n,
                                            f.filtered.d,
                                            f.filtered.n,
                                            st.d,
                                            st.n
                                        ));
                                    }
                                    Ok(o)
                                };
                                res.push((i, one()));
                            }
                            res
                        })
                    })
                    .collect();
                let mut all: Vec<(usize, Result<String>)> = handles
                    .into_iter()
                    .flat_map(|h| h.join().expect("worker"))
                    .collect();
                all.sort_by_key(|x| x.0);
                all.into_iter().map(|x| x.1).collect()
            });
            writeln!(
                out,
                "pair_id\ttable\trule\td\tn\td_filtered\tn_filtered\td_stable\tn_stable"
            )?;
            for r in results {
                out.write_all(r?.as_bytes())?;
            }
        }
    }
    out.flush()?;
    Ok(())
}
