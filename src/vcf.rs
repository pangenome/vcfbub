use std::io;
use std::str::FromStr;

use memchr::{memchr, memchr_iter};

/// Zero-copy view of the first 8 VCF columns needed by `vcfbub`.
#[derive(Debug, Clone, Copy)]
pub struct VcfFields<'a> {
    pub pos: u64,
    pub id: &'a [u8],
    pub ref_allele: &'a [u8],
    pub alt_field: &'a [u8],
    pub info: &'a [u8],
}

#[inline]
fn parse_ascii<T: FromStr>(bytes: &[u8]) -> Option<T> {
    std::str::from_utf8(bytes).ok()?.parse().ok()
}

#[inline]
fn split_simd(bytes: &[u8], delim: u8) -> impl Iterator<Item = &[u8]> {
    let mut it = memchr_iter(delim, bytes);
    let mut start = 0usize;
    let mut done = false;
    std::iter::from_fn(move || {
        if done {
            return None;
        }
        if let Some(pos) = it.next() {
            let part = &bytes[start..pos];
            start = pos + 1;
            Some(part)
        } else {
            done = true;
            Some(&bytes[start..])
        }
    })
}

#[inline]
fn next_col<'a>(rest: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let idx = memchr(b'\t', rest).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "VCF record has fewer than 8 tab-delimited columns",
        )
    })?;
    let col = &rest[..idx];
    *rest = &rest[idx + 1..];
    Ok(col)
}

/// Parses columns 0..8 of a VCF data line without touching genotypes (column 8+).
#[inline]
pub fn parse_vcf_fields(line: &[u8]) -> io::Result<VcfFields<'_>> {
    let mut rest = line.trim_ascii_end();
    let _chrom = next_col(&mut rest)?;
    let pos = parse_ascii(next_col(&mut rest)?).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "invalid POS integer in VCF")
    })?;
    let id = next_col(&mut rest)?;
    let ref_allele = next_col(&mut rest)?;
    let alt_field = next_col(&mut rest)?;
    let _qual = next_col(&mut rest)?;
    let _filter = next_col(&mut rest)?;
    let info = match memchr(b'\t', rest) {
        Some(idx) => &rest[..idx],
        None => rest,
    };

    Ok(VcfFields {
        pos,
        id,
        ref_allele,
        alt_field,
        info,
    })
}

/// Parses `LV` from `INFO`, stopping immediately once found (defaults to `0`).
#[inline]
pub fn parse_lv(info: &[u8]) -> io::Result<i32> {
    if info.is_empty() || info == b"." {
        return Ok(0);
    }
    for tag in split_simd(info, b';') {
        if let Some(val) = tag.strip_prefix(b"LV=") {
            let first = match memchr(b',', val) {
                Some(c) => &val[..c],
                None => val,
            };
            // htslib reads a missing LV ('.' or empty) as i32::MIN, which passes every -l.
            if first.is_empty() || first == b"." {
                return Ok(i32::MIN);
            }
            return parse_ascii(first).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid LV integer in VCF")
            });
        }
    }
    Ok(0)
}

/// Parses `PS` from `INFO`, stopping immediately once found.
#[inline]
pub fn parse_ps(info: &[u8]) -> Option<&[u8]> {
    if info.is_empty() || info == b"." {
        return None;
    }
    for tag in split_simd(info, b';') {
        if let Some(val) = tag.strip_prefix(b"PS=") {
            let first = match memchr(b',', val) {
                Some(c) => &val[..c],
                None => val,
            };
            // Like htslib, a '.' PS is looked up as the ID "." (vcfbub 0.1.2).
            return (!first.is_empty()).then_some(first);
        }
    }
    None
}

/// Computes `(ref_len, max_allele_len)`. When `need_alt` is `false` (i.e. only
/// `-r` / `--max-ref-length` is active), skips scanning `alt_field`.
#[inline]
pub fn compute_ref_and_max_allele(
    ref_allele: &[u8],
    alt_field: &[u8],
    need_alt: bool,
) -> (usize, usize) {
    let ref_len = ref_allele.len();
    if !need_alt {
        return (ref_len, ref_len);
    }
    let mut max_len = ref_len;
    for alt in split_simd(alt_field, b',') {
        max_len = max_len.max(alt.len());
    }
    (ref_len, max_len)
}
