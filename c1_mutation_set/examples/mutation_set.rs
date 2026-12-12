//! Mutation set object study (candidates C1 and C10; analysis/c1_mutation_set).
//!
//! Usage:
//!   mutation_set encode  LIST.tsv OUT_DIR SIZES.tsv THREADS
//!       LIST.tsv: name <tab> profile path. Writes OUT_DIR/<name>.castm, encoding
//!       each profile twice to check the bytes are identical and decoding it to
//!       check the round trip. SIZES.tsv: name, sites, object_bytes,
//!       bits_per_site, entropy_bytes (log2 of the number of N-subsets of 2^64,
//!       plus 2 bits per allele: the least any exact encoding of this set needs).
//!   mutation_set allpairs LIST.tsv OUT.tsv BLOCK THREADS
//!       LIST.tsv: name <tab> object path. OUT.tsv: a, b, d, n from the objects
//!       alone, rows in LIST order.
//!   mutation_set consensus LIST.tsv OUT_PREFIX
//!       LIST.tsv: name <tab> profile path. One streaming merge of all profiles.
//!       The consensus allele of a site is its most common allele among the
//!       genomes that carry it (ties: A < C < G < T). A *core* site is carried by
//!       at least half of the genomes. A *derived allele* is a carried allele that
//!       is not the consensus allele. Writes
//!         OUT_PREFIX.isolates.tsv  per genome: sites, core sites carried, core
//!             sites absent, derived alleles at core sites, sites not core,
//!             derived alleles at non-core sites, and delta object sizes (below)
//!         OUT_PREFIX.carriers.tsv  carriers, then the number of derived variants
//!             (site and allele) with that many carriers, at core and non-core sites
//!         OUT_PREFIX.summary.tsv   genomes, union sites, core sites, codebook bytes
//!       Delta object (study only): a published core codebook (site hashes and
//!       consensus alleles, Rice coded) plus, per genome, the absent core sites
//!       and the derived core sites as Rice-coded codebook indices (2 bits per
//!       derived allele) and the non-core sites as a full mutation set object
//!       body. Two passes: the first counts, the second sizes.

use anyhow::{bail, Context, Result};
use c1_mutation_set as mso;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

fn list(path: &str) -> Result<Vec<(String, PathBuf)>> {
    let s = std::fs::read_to_string(path).with_context(|| path.to_string())?;
    s.lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let (a, b) = l.split_once('\t').context("no tab")?;
            Ok((a.to_string(), b.into()))
        })
        .collect()
}

fn par<T: Send>(n: usize, threads: usize, f: impl Fn(usize) -> Result<T> + Sync) -> Result<Vec<T>> {
    let next = AtomicUsize::new(0);
    let out = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= n {
                    break;
                }
                let r = f(i);
                out.lock().unwrap().push((i, r));
            });
        }
    });
    let mut v = out.into_inner().unwrap();
    v.sort_by_key(|x| x.0);
    v.into_iter().map(|x| x.1).collect()
}

/// log2 of C(2^64, n), the bits needed to name one n-subset of 2^64.
fn subset_bits(n: u64) -> f64 {
    // sum_{i<n} log2((2^64 - i) / (i + 1)), via lgamma-free Stirling: 64n - log2 n!
    let mut lf = 0.0f64; // log2 n!
    if n > 0 {
        let x = n as f64;
        lf = (x * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI * x).ln()) / std::f64::consts::LN_2;
    }
    64.0 * n as f64 - lf
}

fn encode(a: &[String]) -> Result<()> {
    let items = list(&a[0])?;
    let dir = PathBuf::from(&a[1]);
    std::fs::create_dir_all(&dir)?;
    let threads: usize = a[3].parse()?;
    let rows = par(items.len(), threads, |i| {
        let (name, path) = &items[i];
        let p = cast::read_profile(path).with_context(|| path.display().to_string())?;
        let m = mso::from_profile(&p)?;
        let b1 = mso::to_bytes(&m);
        let b2 = mso::to_bytes(&mso::from_profile(&p)?);
        if b1 != b2 {
            bail!("{name}: two encodings differ");
        }
        let back = mso::from_bytes(&b1)?;
        if back != m {
            bail!("{name}: round trip differs");
        }
        std::fs::write(dir.join(format!("{name}.castm")), &b1)?;
        let n = m.hashes.len() as u64;
        let ent = (subset_bits(n) + 2.0 * n as f64) / 8.0;
        Ok(format!(
            "{name}\t{n}\t{}\t{:.2}\t{:.0}",
            b1.len(),
            b1.len() as f64 * 8.0 / n as f64,
            ent
        ))
    })?;
    let mut w = BufWriter::new(std::fs::File::create(&a[2])?);
    writeln!(w, "name\tsites\tobject_bytes\tbits_per_site\tentropy_bytes")?;
    for r in rows {
        writeln!(w, "{r}")?;
    }
    Ok(())
}

fn allpairs(a: &[String]) -> Result<()> {
    let items = list(&a[0])?;
    let block: usize = a[2].parse()?;
    let threads: usize = a[3].parse()?;
    let n = items.len();
    let nb = n.div_ceil(block);
    let load = |bi: usize| -> Result<Vec<mso::MutationSet>> {
        items[bi * block..((bi + 1) * block).min(n)]
            .iter()
            .map(|(_, p)| Ok(mso::from_bytes(&std::fs::read(p)?)?))
            .collect()
    };
    let mut rows: Vec<(usize, usize, u64, u64)> = Vec::new();
    for bi in 0..nb {
        let pa = load(bi)?;
        for bj in bi..nb {
            let pb = if bj == bi { None } else { Some(load(bj)?) };
            let pbr = pb.as_ref().unwrap_or(&pa);
            let jobs: Vec<(usize, usize)> = (0..pa.len())
                .flat_map(|i| (0..pbr.len()).map(move |j| (i, j)))
                .filter(|&(i, j)| bj != bi || j > i)
                .collect();
            let r = par(jobs.len(), threads, |k| {
                let (i, j) = jobs[k];
                let c = mso::distance(&pa[i], &pbr[j])?;
                Ok((bi * block + i, bj * block + j, c.d, c.n))
            })?;
            rows.extend(r);
        }
    }
    rows.sort();
    let mut w = BufWriter::new(std::fs::File::create(&a[1])?);
    writeln!(w, "a\tb\td\tn")?;
    for (i, j, d, nn) in rows {
        writeln!(w, "{}\t{}\t{d}\t{nn}", items[i].0, items[j].0)?;
    }
    Ok(())
}

/// Streams the (id << 2 | allele) words of a profile file.
struct ProfileStream {
    r: BufReader<std::fs::File>,
    left: u64,
}

impl ProfileStream {
    fn open(p: &PathBuf) -> Result<(Self, String, u8)> {
        let mut r = BufReader::with_capacity(1 << 16, std::fs::File::open(p)?);
        let mut m = [0u8; 8];
        r.read_exact(&mut m)?;
        if &m != b"CASTPROF" {
            bail!("{}: not a profile", p.display());
        }
        let mut l = [0u8; 1];
        r.read_exact(&mut l)?;
        let mut v = vec![0u8; l[0] as usize];
        r.read_exact(&mut v)?;
        let mut kt = [0u8; 2];
        r.read_exact(&mut kt)?;
        let mut c = [0u8; 8];
        r.read_exact(&mut c)?;
        Ok((
            ProfileStream {
                r,
                left: u64::from_le_bytes(c),
            },
            String::from_utf8(v)?,
            kt[0],
        ))
    }
    fn next(&mut self) -> Result<Option<u64>> {
        if self.left == 0 {
            return Ok(None);
        }
        self.left -= 1;
        let mut b = [0u8; 8];
        self.r.read_exact(&mut b)?;
        Ok(Some(u64::from_le_bytes(b)))
    }
}

/// Calls f(id, carriers) for every site of the union, in id order; carriers are
/// (genome index, allele code), genome index ascending.
fn merge(items: &[(String, PathBuf)], mut f: impl FnMut(u64, &[(usize, u8)]) -> Result<()>) -> Result<(String, u8)> {
    let mut streams = Vec::new();
    let mut heap = BinaryHeap::new();
    let mut ver = None;
    for (g, (_, p)) in items.iter().enumerate() {
        let (mut s, v, k) = ProfileStream::open(p)?;
        match &ver {
            None => ver = Some((v, k)),
            Some((v0, k0)) if *v0 != v || *k0 != k => bail!("mixed spec versions or k"),
            _ => {}
        }
        if let Some(x) = s.next()? {
            heap.push(Reverse((x >> 2, g, (x & 3) as u8)));
        }
        streams.push(s);
    }
    let mut car: Vec<(usize, u8)> = Vec::new();
    while let Some(Reverse((id, g, al))) = heap.pop() {
        car.clear();
        car.push((g, al));
        if let Some(x) = streams[g].next()? {
            heap.push(Reverse((x >> 2, g, (x & 3) as u8)));
        }
        while let Some(Reverse((id2, _, _))) = heap.peek() {
            if *id2 != id {
                break;
            }
            let Reverse((_, g2, al2)) = heap.pop().unwrap();
            car.push((g2, al2));
            if let Some(x) = streams[g2].next()? {
                heap.push(Reverse((x >> 2, g2, (x & 3) as u8)));
            }
        }
        car.sort_unstable();
        f(id, &car)?;
    }
    Ok(ver.context("empty list")?)
}

fn majority(car: &[(usize, u8)]) -> u8 {
    let mut c = [0u32; 4];
    for &(_, a) in car {
        c[a as usize] += 1;
    }
    let mut best = 0;
    for a in 1..4 {
        if c[a] > c[best] {
            best = a;
        }
    }
    best as u8
}

/// Rice size in bits of ascending values in [0, universe), streamed.
#[derive(Clone, Default)]
struct RiceSize {
    b: u8,
    prev: u64,
    bits: u64,
}

impl RiceSize {
    fn new(count: u64, universe: u64) -> Self {
        // floor(log2(universe / count)), 0 when count >= universe / 2
        let b = if count == 0 { 0 } else { (universe / count).max(1).ilog2() as u8 };
        RiceSize { b, prev: 0, bits: 0 }
    }
    fn push(&mut self, x: u64) {
        let g = x - self.prev;
        self.prev = x;
        self.bits += (g >> self.b) + 1 + self.b as u64;
    }
}

#[derive(Clone, Default)]
struct Counts {
    sites: u64,
    core_present: u64,
    core_absent: u64,
    derived_core: u64,
    noncore: u64,
    derived_noncore: u64,
}

fn consensus(a: &[String]) -> Result<()> {
    let items = list(&a[0])?;
    let out = &a[1];
    let g = items.len();
    let half = g.div_ceil(2);
    // Pass 1: counts, carrier histogram, codebook.
    let mut cnt = vec![Counts::default(); g];
    let mut hist_core: Vec<u64> = vec![0; g + 1];
    let mut hist_non: Vec<u64> = vec![0; g + 1];
    let mut union = 0u64;
    let mut ncore = 0u64;
    let mut present = vec![false; g];
    let (ver, k) = merge(&items, |_, car| {
        union += 1;
        let maj = majority(car);
        let core = car.len() >= half;
        let mut per = [0u64; 4];
        for &(gi, al) in car {
            let c = &mut cnt[gi];
            c.sites += 1;
            if core {
                c.core_present += 1;
                if al != maj {
                    c.derived_core += 1;
                }
            } else {
                c.noncore += 1;
                if al != maj {
                    c.derived_noncore += 1;
                }
            }
            per[al as usize] += 1;
        }
        for al in 0..4 {
            if al as u8 != maj && per[al] > 0 {
                if core {
                    hist_core[per[al] as usize] += 1;
                } else {
                    hist_non[per[al] as usize] += 1;
                }
            }
        }
        if core {
            ncore += 1;
            for p in present.iter_mut() {
                *p = false;
            }
            for &(gi, _) in car {
                present[gi] = true;
            }
            for (gi, p) in present.iter().enumerate() {
                if !p {
                    cnt[gi].core_absent += 1;
                }
            }
        }
        Ok(())
    })?;
    // Pass 2: sizes. Codebook in id order; indices into it.
    let mut ra: Vec<RiceSize> = cnt.iter().map(|c| RiceSize::new(c.core_absent, ncore)).collect();
    let mut rd: Vec<RiceSize> = cnt.iter().map(|c| RiceSize::new(c.derived_core, ncore)).collect();
    let mut priv_hashes: Vec<Vec<u64>> = vec![Vec::new(); g];
    let mut code_hashes: Vec<u64> = Vec::with_capacity(ncore as usize);
    let mut idx = 0u64;
    merge(&items, |id, car| {
        let core = car.len() >= half;
        if core {
            let maj = majority(car);
            code_hashes.push(mso::site_hash64(&ver, k, id));
            let mut j = 0;
            for gi in 0..g {
                if j < car.len() && car[j].0 == gi {
                    if car[j].1 != maj {
                        rd[gi].push(idx);
                    }
                    j += 1;
                } else {
                    ra[gi].push(idx);
                }
            }
            idx += 1;
        } else {
            let h = mso::site_hash64(&ver, k, id);
            for &(gi, _) in car {
                priv_hashes[gi].push(h);
            }
        }
        Ok(())
    })?;
    code_hashes.sort_unstable();
    let book_bytes = mso::rice_encode(&code_hashes, mso::rice_param(code_hashes.len() as u64)).len() as u64
        + ncore.div_ceil(4);
    let header = 8 + 1 + ver.len() as u64 + 3 + 9 + 32; // as the full object header, without the Rice fields
    let mut w = BufWriter::new(std::fs::File::create(format!("{out}.isolates.tsv"))?);
    writeln!(
        w,
        "name\tsites\tcore_present\tcore_absent\tderived_core\tnoncore\tderived_noncore\tabsent_bytes\tderived_bytes\tnoncore_bytes\tdelta_bytes"
    )?;
    for gi in 0..g {
        let mut ph = std::mem::take(&mut priv_hashes[gi]);
        ph.sort_unstable();
        let nb = mso::rice_encode(&ph, mso::rice_param(ph.len() as u64)).len() as u64
            + (ph.len() as u64).div_ceil(4);
        let c = &cnt[gi];
        let ab = ra[gi].bits.div_ceil(8) + 9;
        let db = rd[gi].bits.div_ceil(8) + c.derived_core.div_ceil(4) + 9;
        let nbb = nb + 9;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{ab}\t{db}\t{nbb}\t{}",
            items[gi].0,
            c.sites,
            c.core_present,
            c.core_absent,
            c.derived_core,
            c.noncore,
            c.derived_noncore,
            header + ab + db + nbb
        )?;
    }
    let mut w = BufWriter::new(std::fs::File::create(format!("{out}.carriers.tsv"))?);
    writeln!(w, "carriers\tcore_variants\tnoncore_variants")?;
    for c in 1..=g {
        writeln!(w, "{c}\t{}\t{}", hist_core[c], hist_non[c])?;
    }
    let mut w = BufWriter::new(std::fs::File::create(format!("{out}.summary.tsv"))?);
    writeln!(w, "genomes\tunion_sites\tcore_sites\tcodebook_bytes")?;
    writeln!(w, "{g}\t{union}\t{ncore}\t{book_bytes}")?;
    Ok(())
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("encode") if a.len() == 6 => encode(&a[2..]),
        Some("allpairs") if a.len() == 6 => allpairs(&a[2..]),
        Some("consensus") if a.len() == 4 => consensus(&a[2..]),
        _ => bail!("usage: see the top of examples/mutation_set.rs"),
    }
}
