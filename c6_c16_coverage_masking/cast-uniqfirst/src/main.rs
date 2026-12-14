//! cast-uniqfirst RAW.castp MASKED.castp OUT.castp
//!
//! `cast profile` (cast 1-dev.1) counts copies for the single-copy filter on the
//! sequence it is given. Given a masked assembly, a repeat with one copy masked
//! (two or more N in the window) then looks single-copy (record 0011 counts such a
//! window as no copy), which record 0007 forbids: "The single-copy filter counts
//! site identifiers in the assembly before the per-base mask. The mask then
//! removes sites; it never makes a site single-copy."
//!
//! The record 0007 profile is the masked profile restricted to sites that are also
//! in the profile of the same assembly unmasked. A site in both has the same window
//! bases, so the same allele and position. Proof that this is the whole rule: a site
//! that is single-copy on the unmasked assembly and whose window has no masked base
//! is single-copy on the masked assembly too (masking only removes copies), so it is
//! in the masked profile; the intersection therefore keeps exactly those sites.
//!
//! The output follows record 0010 byte for byte; positions come from MASKED (the
//! same contigs and offsets as RAW). Prints the profile hash and counts as TSV.
use anyhow::{bail, Context, Result};
use cast::io::read_profile;
use sha2::{Digest, Sha256};
use std::io::Write;
use std::path::Path;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 4 {
        bail!("usage: cast-uniqfirst RAW.castp MASKED.castp OUT.castp");
    }
    let raw = read_profile(Path::new(&a[1])).with_context(|| a[1].clone())?;
    let msk = read_profile(Path::new(&a[2])).with_context(|| a[2].clone())?;
    if raw.spec_version() != msk.spec_version() || raw.k() != msk.k() {
        bail!("spec version or k differ: {} k{} against {} k{}", raw.spec_version(), raw.k(), msk.spec_version(), msk.k());
    }
    let (rs, ms, mp) = (raw.sites(), msk.sites(), msk.positions());
    let mut keep = Vec::with_capacity(ms.len());
    let (mut i, mut j, mut allele_mismatch) = (0usize, 0usize, 0u64);
    while i < rs.len() && j < ms.len() {
        if rs[i].id < ms[j].id {
            i += 1;
        } else if rs[i].id > ms[j].id {
            j += 1;
        } else {
            if rs[i].allele != ms[j].allele {
                allele_mismatch += 1; // cannot happen for the same assembly; counted, not kept
            } else {
                keep.push(j);
            }
            i += 1;
            j += 1;
        }
    }
    let v = msk.spec_version().as_bytes();
    let mut h = Vec::with_capacity(27 + v.len() + 8 * keep.len());
    h.extend_from_slice(b"CASTPROF");
    h.push(v.len() as u8);
    h.extend_from_slice(v);
    h.push(msk.k());
    h.push(msk.input_type() as u8);
    h.extend_from_slice(&(keep.len() as u64).to_le_bytes());
    for &j in &keep {
        let code = match ms[j].allele { b'A' => 0u64, b'C' => 1, b'G' => 2, b'T' => 3, x => bail!("allele {x}") };
        h.extend_from_slice(&((ms[j].id << 2) | code).to_le_bytes());
    }
    let hash: String = Sha256::digest(&h).iter().map(|x| format!("{x:02x}")).collect();
    let tmp = format!("{}.tmp{}", a[3], std::process::id());
    {
        let mut f = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
        f.write_all(&h)?;
        f.write_all(b"CASTPOS1")?;
        f.write_all(&(keep.len() as u64).to_le_bytes())?;
        for &j in &keep {
            f.write_all(&mp[j].contig.to_le_bytes())?;
            f.write_all(&mp[j].offset.to_le_bytes())?;
        }
        f.flush()?;
    }
    std::fs::rename(&tmp, &a[3])?;
    println!("profile_hash\t{hash}");
    println!("sites_raw\t{}\nsites_masked\t{}\nsites\t{}\nremoved_falsely_single_copy\t{}\nallele_mismatch\t{}",
        rs.len(), ms.len(), keep.len(), ms.len() - keep.len() - allele_mismatch as usize, allele_mismatch);
    Ok(())
}
