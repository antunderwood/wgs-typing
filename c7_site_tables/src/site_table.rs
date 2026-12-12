//! Per-species site property tables (candidate C7, PROPOSED, not in force).
//!
//! A site table is built once from a frozen panel of public profiles of one
//! species. For each site identifier seen in at least 2 panel profiles it holds
//! the number of panel profiles that carry the site (`presence`) and how many
//! carry each allele. A **stable rule** in the table header marks a site as
//! stable when it is common in the panel (`presence >= min_presence`) and nearly
//! monomorphic (`presence - largest allele count <= max_minor`).
//!
//! `d_stable` and `n_stable` are `d` and `n` over the shared sites that the
//! table marks stable. They depend on the two profiles, the spec version and the
//! table, which is identified by the SHA-256 of its file. They do not depend on
//! any other isolate once the table is frozen; whether a frozen table satisfies
//! the pairwise-intrinsic requirement is an open question for the human
//! (`docs/OPEN_QUESTIONS.md` section 7). Nothing in the profile, the plain
//! distance or the recombination filter reads a site table.
//!
//! Rationale, to be tested rather than assumed: a recombination import brings
//! alleles that already segregate in the species, so its differences fall on
//! sites that are polymorphic in a diverse panel. A new clonal mutation usually
//! falls on a site that is monomorphic in the panel. The cost is that a clonal
//! mutation on a polymorphic site is not counted.

use cast::Profile;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use thiserror::Error;

const MAGIC: &[u8; 8] = b"CASTSTB1";

/// Largest panel: counts are stored as u16.
pub const MAX_PANEL: usize = u16::MAX as usize;

/// Per-site panel counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SiteRecord {
    pub id: u64,
    /// Panel profiles that carry this site (single-copy, clean flanks).
    pub presence: u16,
    /// Panel profiles carrying A, C, G, T as the canonical allele.
    pub counts: [u16; 4],
}

impl SiteRecord {
    /// Panel profiles that carry another allele than the most common one.
    pub fn minor(&self) -> u16 {
        self.presence - self.counts.iter().max().copied().unwrap_or(0)
    }
}

/// Which sites count as stable.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StableRule {
    /// Smallest presence count; at least 2 (sites seen once are not stored).
    pub min_presence: u16,
    /// Largest minor allele count.
    pub max_minor: u16,
    /// What to do with a shared site the table cannot judge (not stored, or
    /// presence below `min_presence`). `false`: drop it (only sites known to be
    /// common and monomorphic count). `true`: keep it (only sites known to be
    /// polymorphic are dropped).
    pub keep_unseen: bool,
}

impl StableRule {
    pub fn is_stable(&self, r: &SiteRecord) -> bool {
        if r.presence < self.min_presence {
            return self.keep_unseen;
        }
        r.minor() <= self.max_minor
    }
    /// Whether a shared site that is not in the table counts.
    pub fn absent_is_stable(&self) -> bool {
        self.keep_unseen
    }
    /// `min_presence` as `ceil(pct * panel / 100)`, at least 2, in integers only.
    pub fn from_percent(
        pct: u8,
        panel: usize,
        max_minor: u16,
        keep_unseen: bool,
    ) -> Result<Self, SiteTableError> {
        if pct > 100 {
            return Err(SiteTableError::Param(format!(
                "presence percentage {pct} is above 100"
            )));
        }
        let c = (pct as usize * panel).div_ceil(100).max(2);
        Ok(StableRule {
            min_presence: u16::try_from(c)
                .map_err(|_| SiteTableError::Param("panel too large".into()))?,
            max_minor,
            keep_unseen,
        })
    }
}

/// A frozen site table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteTable {
    pub spec_version: String,
    pub k: u8,
    /// Free text naming the species, for example `Campylobacter jejuni`.
    pub species: String,
    /// Table version label, for example `campy-2026-12-12`.
    pub label: String,
    /// Profile hashes of the panel, sorted ascending, no duplicates.
    pub panel: Vec<String>,
    pub rule: StableRule,
    /// Sites with presence >= 2, in ascending identifier order.
    pub records: Vec<SiteRecord>,
}

/// d and n over stable shared sites.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StableComparison {
    pub d: u64,
    pub n: u64,
}

#[derive(Debug, Error)]
pub enum SiteTableError {
    #[error("{0}")]
    Param(String),
    #[error("panel profile {0} is given twice")]
    Duplicate(String),
    #[error("cannot mix spec versions or k in one table: {a} and {b}")]
    Mixed { a: String, b: String },
    #[error("table is for {table}, profile is {profile}; refusing to compare")]
    Version { table: String, profile: String },
    #[error("{path}: not a valid site table: {reason}")]
    Bad { path: PathBuf, reason: String },
    #[error("{path}: {source}")]
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
}

/// Accumulates panel profiles into site counts. Order of `add` calls does not
/// change the result.
pub struct TableBuilder {
    spec_version: Option<String>,
    k: u8,
    panel: Vec<String>,
    // presence 1 included while building
    records: Vec<SiteRecord>,
}

impl Default for TableBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl TableBuilder {
    pub fn new() -> Self {
        TableBuilder {
            spec_version: None,
            k: 0,
            panel: Vec::new(),
            records: Vec::new(),
        }
    }

    pub fn add(&mut self, p: &Profile) -> Result<(), SiteTableError> {
        match &self.spec_version {
            None => {
                self.spec_version = Some(p.spec_version().to_string());
                self.k = p.k();
            }
            Some(v) if v != p.spec_version() || self.k != p.k() => {
                return Err(SiteTableError::Mixed {
                    a: format!("{v} k={}", self.k),
                    b: format!("{} k={}", p.spec_version(), p.k()),
                })
            }
            _ => {}
        }
        if self.panel.len() >= MAX_PANEL {
            return Err(SiteTableError::Param(format!(
                "a panel holds at most {MAX_PANEL} profiles"
            )));
        }
        self.panel.push(p.hash());
        let old = std::mem::take(&mut self.records);
        let sites = p.sites();
        let mut out = Vec::with_capacity(old.len() + sites.len());
        let (mut i, mut j) = (0, 0);
        let rec = |id: u64, allele: u8| {
            let mut counts = [0u16; 4];
            counts[allele_index(allele)] = 1;
            SiteRecord {
                id,
                presence: 1,
                counts,
            }
        };
        while i < old.len() || j < sites.len() {
            if j == sites.len() || (i < old.len() && old[i].id < sites[j].id) {
                out.push(old[i]);
                i += 1;
            } else if i == old.len() || sites[j].id < old[i].id {
                out.push(rec(sites[j].id, sites[j].allele));
                j += 1;
            } else {
                let mut r = old[i];
                r.presence += 1;
                r.counts[allele_index(sites[j].allele)] += 1;
                out.push(r);
                i += 1;
                j += 1;
            }
        }
        self.records = out;
        Ok(())
    }

    /// Freeze the table. `min_presence_pct` and `max_minor` set the stable rule.
    pub fn finish(
        mut self,
        species: &str,
        label: &str,
        min_presence_pct: u8,
        max_minor: u16,
        keep_unseen: bool,
    ) -> Result<SiteTable, SiteTableError> {
        let spec_version = self
            .spec_version
            .ok_or_else(|| SiteTableError::Param("the panel is empty".into()))?;
        for (what, s) in [("species", species), ("label", label)] {
            if s.is_empty() || s.contains(['\n', '\t', '=']) || !s.is_ascii() {
                return Err(SiteTableError::Param(format!(
                    "{what} must be non-empty ASCII without tab, newline or '='"
                )));
            }
        }
        self.panel.sort();
        if let Some(w) = self.panel.windows(2).find(|w| w[0] == w[1]) {
            return Err(SiteTableError::Duplicate(w[0].clone()));
        }
        let rule =
            StableRule::from_percent(min_presence_pct, self.panel.len(), max_minor, keep_unseen)?;
        self.records.retain(|r| r.presence >= 2);
        Ok(SiteTable {
            spec_version,
            k: self.k,
            species: species.to_string(),
            label: label.to_string(),
            panel: self.panel,
            rule,
            records: self.records,
        })
    }
}

fn allele_index(a: u8) -> usize {
    match a {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        other => unreachable!("allele {other} is not A, C, G or T"),
    }
}

impl SiteTable {
    fn header(&self) -> String {
        let mut h = String::new();
        h.push_str(&format!("spec_version={}\n", self.spec_version));
        h.push_str(&format!("k={}\n", self.k));
        h.push_str(&format!("species={}\n", self.species));
        h.push_str(&format!("label={}\n", self.label));
        h.push_str(&format!("min_presence={}\n", self.rule.min_presence));
        h.push_str(&format!("max_minor={}\n", self.rule.max_minor));
        h.push_str(&format!(
            "unseen={}\n",
            if self.rule.keep_unseen {
                "keep"
            } else {
                "drop"
            }
        ));
        h.push_str(&format!("panel_size={}\n", self.panel.len()));
        for p in &self.panel {
            h.push_str(&format!("panel={p}\n"));
        }
        h
    }

    /// The whole file. Its SHA-256 is the table hash.
    pub fn to_bytes(&self) -> Vec<u8> {
        let h = self.header();
        let mut b = Vec::with_capacity(8 + 8 + h.len() + 8 + 18 * self.records.len());
        b.extend_from_slice(MAGIC);
        b.extend_from_slice(&(h.len() as u64).to_le_bytes());
        b.extend_from_slice(h.as_bytes());
        b.extend_from_slice(&(self.records.len() as u64).to_le_bytes());
        for r in &self.records {
            b.extend_from_slice(&r.id.to_le_bytes());
            b.extend_from_slice(&r.presence.to_le_bytes());
            for c in r.counts {
                b.extend_from_slice(&c.to_le_bytes());
            }
        }
        b
    }

    pub fn hash(&self) -> String {
        hex(&Sha256::digest(self.to_bytes()))
    }

    /// Write the table; returns its hash.
    pub fn write(&self, path: &Path) -> Result<String, SiteTableError> {
        let bytes = self.to_bytes();
        let io = |source| SiteTableError::Io {
            path: path.to_path_buf(),
            source,
        };
        let mut f = BufWriter::new(File::create(path).map_err(io)?);
        f.write_all(&bytes).map_err(io)?;
        f.flush().map_err(io)?;
        Ok(hex(&Sha256::digest(&bytes)))
    }

    /// Read and check a table. Returns it with its hash.
    pub fn read(path: &Path) -> Result<(SiteTable, String), SiteTableError> {
        let bytes = std::fs::read(path).map_err(|source| SiteTableError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        let bad = |reason: &str| SiteTableError::Bad {
            path: path.to_path_buf(),
            reason: reason.to_string(),
        };
        if bytes.len() < 24 || &bytes[..8] != MAGIC {
            return Err(bad("does not start with CASTSTB1"));
        }
        let hlen = u64::from_le_bytes(bytes[8..16].try_into().unwrap()) as usize;
        let hend = 16usize
            .checked_add(hlen)
            .filter(|&e| e + 8 <= bytes.len())
            .ok_or_else(|| bad("header length"))?;
        let header =
            std::str::from_utf8(&bytes[16..hend]).map_err(|_| bad("header is not UTF-8"))?;
        let mut kv: Vec<(&str, &str)> = Vec::new();
        for line in header.lines() {
            let (k, v) = line.split_once('=').ok_or_else(|| bad("header line"))?;
            kv.push((k, v));
        }
        let one = |key: &str| -> Result<&str, SiteTableError> {
            let v: Vec<&str> = kv.iter().filter(|(k, _)| *k == key).map(|x| x.1).collect();
            if v.len() != 1 {
                return Err(bad(&format!("header needs exactly one {key}")));
            }
            Ok(v[0])
        };
        let num = |key: &str| -> Result<u64, SiteTableError> {
            one(key)?
                .parse::<u64>()
                .map_err(|_| bad(&format!("{key} is not a number")))
        };
        let panel: Vec<String> = kv
            .iter()
            .filter(|(k, _)| *k == "panel")
            .map(|x| x.1.to_string())
            .collect();
        if panel.len() as u64 != num("panel_size")? || panel.windows(2).any(|w| w[0] >= w[1]) {
            return Err(bad("panel list does not match panel_size or is not sorted"));
        }
        let table = SiteTable {
            spec_version: one("spec_version")?.to_string(),
            k: u8::try_from(num("k")?).map_err(|_| bad("k"))?,
            species: one("species")?.to_string(),
            label: one("label")?.to_string(),
            rule: StableRule {
                min_presence: u16::try_from(num("min_presence")?).map_err(|_| bad("rule"))?,
                max_minor: u16::try_from(num("max_minor")?).map_err(|_| bad("rule"))?,
                keep_unseen: match one("unseen")? {
                    "keep" => true,
                    "drop" => false,
                    _ => return Err(bad("unseen must be keep or drop")),
                },
            },
            panel,
            records: Vec::new(),
        };
        if table.header() != header {
            return Err(bad("header is not in canonical form"));
        }
        let n = u64::from_le_bytes(bytes[hend..hend + 8].try_into().unwrap()) as usize;
        let body = &bytes[hend + 8..];
        if n.checked_mul(18) != Some(body.len()) {
            return Err(bad("record count does not fit the file size"));
        }
        let psize = table.panel.len();
        let mut records = Vec::with_capacity(n);
        for c in body.chunks_exact(18) {
            let u16at = |i: usize| u16::from_le_bytes([c[i], c[i + 1]]);
            let r = SiteRecord {
                id: u64::from_le_bytes(c[..8].try_into().unwrap()),
                presence: u16at(8),
                counts: [u16at(10), u16at(12), u16at(14), u16at(16)],
            };
            let sum: u32 = r.counts.iter().map(|&x| x as u32).sum();
            if r.presence < 2 || sum != r.presence as u32 || r.presence as usize > psize {
                return Err(bad("record counts are inconsistent"));
            }
            if records.last().is_some_and(|p: &SiteRecord| p.id >= r.id) {
                return Err(bad("records are not in strictly ascending order"));
            }
            records.push(r);
        }
        let hash = hex(&Sha256::digest(&bytes));
        Ok((SiteTable { records, ..table }, hash))
    }

    fn check(&self, p: &Profile) -> Result<(), SiteTableError> {
        if p.spec_version() != self.spec_version || p.k() != self.k {
            return Err(SiteTableError::Version {
                table: format!("{} k={}", self.spec_version, self.k),
                profile: format!("{} k={}", p.spec_version(), p.k()),
            });
        }
        Ok(())
    }

    /// d and n over shared sites that `rule` marks stable. Use `self.rule` for
    /// anything but a study.
    pub fn stable_distance(
        &self,
        a: &Profile,
        b: &Profile,
        rule: &StableRule,
    ) -> Result<StableComparison, SiteTableError> {
        self.check(a)?;
        self.check(b)?;
        let (sa, sb, t) = (a.sites(), b.sites(), &self.records);
        let (mut i, mut j, mut x) = (0, 0, 0);
        let (mut d, mut n) = (0u64, 0u64);
        while i < sa.len() && j < sb.len() {
            match sa[i].id.cmp(&sb[j].id) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    let id = sa[i].id;
                    while x < t.len() && t[x].id < id {
                        x += 1;
                    }
                    let stable = if x < t.len() && t[x].id == id {
                        rule.is_stable(&t[x])
                    } else {
                        rule.absent_is_stable()
                    };
                    if stable {
                        n += 1;
                        d += (sa[i].allele != sb[j].allele) as u64;
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        Ok(StableComparison { d, n })
    }

    /// Number of stored sites that `rule` marks stable.
    pub fn stable_count(&self, rule: &StableRule) -> usize {
        self.records.iter().filter(|r| rule.is_stable(r)).count()
    }
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|x| format!("{x:02x}")).collect()
}

/// Parameters of the table-guided import mask (C7 follow-up, study only).
///
/// A difference is **poly** when the table holds its site with at least
/// `min_minor` panel profiles carrying a non-majority allele, else **mono**.
/// Shared sites are ordered by A's contigs and offsets. Inside one contig, poly
/// differences no more than `gap` shared sites apart chain into a run; a run
/// of at least `min_run` poly differences is an import region, from its first
/// to its last poly difference, widened by `margin` shared sites on each side
/// (clipped to the contig). The same is done in B's order. Every shared site in
/// a region of either order is removed from `d` and `n`. So an isolated SNP is
/// kept even on a polymorphic site, and a new (mono) allele inside an import
/// is removed with it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GuideParams {
    pub min_minor: u16,
    pub gap: u64,
    pub min_run: u32,
    pub margin: u64,
}

/// One shared site: (A contig, offset), (B contig, offset), differs, poly.
type SharedSite = ((u32, u32), (u32, u32), bool, bool);

/// Result of the table-guided mask.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GuidedComparison {
    pub d: u64,
    pub n: u64,
    /// Import regions found (in both orders, before the union).
    pub regions: u64,
}

impl SiteTable {
    pub fn guided_distance(
        &self,
        a: &Profile,
        b: &Profile,
        g: &GuideParams,
    ) -> Result<GuidedComparison, SiteTableError> {
        self.check(a)?;
        self.check(b)?;
        let (sa, sb, t) = (a.sites(), b.sites(), &self.records);
        let (pa, pb) = (a.positions(), b.positions());
        // shared sites: (A position, B position, differs, poly)
        let mut shared: Vec<SharedSite> = Vec::new();
        let (mut i, mut j, mut x) = (0, 0, 0);
        while i < sa.len() && j < sb.len() {
            match sa[i].id.cmp(&sb[j].id) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    let id = sa[i].id;
                    while x < t.len() && t[x].id < id {
                        x += 1;
                    }
                    let poly = x < t.len() && t[x].id == id && t[x].minor() >= g.min_minor;
                    shared.push((
                        (pa[i].contig, pa[i].offset),
                        (pb[j].contig, pb[j].offset),
                        sa[i].allele != sb[j].allele,
                        poly,
                    ));
                    i += 1;
                    j += 1;
                }
            }
        }
        let mut masked = vec![false; shared.len()];
        let mut regions = 0u64;
        for side in 0..2 {
            let key = |s: &SharedSite| if side == 0 { s.0 } else { s.1 };
            let mut order: Vec<usize> = (0..shared.len()).collect();
            order.sort_by_key(|&k| key(&shared[k]));
            // walk contig by contig
            let mut start = 0;
            while start < order.len() {
                let contig = key(&shared[order[start]]).0;
                let mut end = start;
                while end < order.len() && key(&shared[order[end]]).0 == contig {
                    end += 1;
                }
                let poly_idx: Vec<usize> = (start..end)
                    .filter(|&r| {
                        let s = &shared[order[r]];
                        s.2 && s.3
                    })
                    .collect();
                let mut p = 0;
                while p < poly_idx.len() {
                    let mut q = p;
                    while q + 1 < poly_idx.len() && (poly_idx[q + 1] - poly_idx[q]) as u64 <= g.gap
                    {
                        q += 1;
                    }
                    if (q - p + 1) as u32 >= g.min_run {
                        regions += 1;
                        let lo = poly_idx[p].saturating_sub(g.margin as usize).max(start);
                        let hi = (poly_idx[q] + g.margin as usize).min(end - 1);
                        for r in lo..=hi {
                            masked[order[r]] = true;
                        }
                    }
                    p = q + 1;
                }
                start = end;
            }
        }
        let (mut d, mut n) = (0u64, 0u64);
        for (k, s) in shared.iter().enumerate() {
            if !masked[k] {
                n += 1;
                d += s.2 as u64;
            }
        }
        Ok(GuidedComparison { d, n, regions })
    }
}
