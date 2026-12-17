use std::io;
use std::str::FromStr;

use memchr::{memchr, memchr_iter};

/// Lengths computed for a single VCF record, keeping reference and alternate
/// allele lengths distinct while preserving legacy max-allele (`-a`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlleleLengths {
    pub ref_len: usize,
    pub max_alt_len: usize,
    pub max_allele_len: usize,
    pub max_indel_len: usize,
}

/// Zero-copy view of the first 8 VCF columns needed by `vcfbub`.
#[derive(Debug, Clone, Copy)]
pub struct VcfFields<'a> {
    pub chrom: &'a [u8],
    pub pos: u64,
    pub id: Option<&'a [u8]>,
    pub ref_allele: &'a [u8],
    pub alt_field: &'a [u8],
    pub info: &'a [u8],
}

/// Relevant fields extracted from the VCF `INFO` column.
#[derive(Debug, Clone, Copy)]
pub struct InfoFields<'a> {
    pub level: i32,
    pub parent_snarl: Option<&'a [u8]>,
    pub end: Option<u64>,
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

#[inline]
fn is_symbolic_allele(alt: &[u8]) -> bool {
    alt.len() >= 2 && alt[0] == b'<' && alt[alt.len() - 1] == b'>'
}

/// Returns `true` if `alt_field` may contain a symbolic allele (`<...>`).
#[inline]
pub fn alt_has_symbolic(alt_field: &[u8]) -> bool {
    memchr(b'<', alt_field).is_some()
}

/// Parses columns 0..8 of a VCF data line without touching genotypes (column 8+).
#[inline]
pub fn parse_vcf_fields(line: &[u8]) -> io::Result<VcfFields<'_>> {
    let mut rest = line.trim_ascii_end();
    let chrom = next_col(&mut rest)?;
    let pos = parse_ascii(next_col(&mut rest)?).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "invalid POS integer in VCF")
    })?;
    let id_bytes = next_col(&mut rest)?;
    let ref_allele = next_col(&mut rest)?;
    let alt_field = next_col(&mut rest)?;
    let _qual = next_col(&mut rest)?;
    let _filter = next_col(&mut rest)?;
    let info = match memchr(b'\t', rest) {
        Some(idx) => &rest[..idx],
        None => rest,
    };
    let id = (!id_bytes.is_empty() && id_bytes != b".").then_some(id_bytes);

    Ok(VcfFields {
        chrom,
        pos,
        id,
        ref_allele,
        alt_field,
        info,
    })
}

/// Parses `LV`, `PS`, and (when `parse_sv` is true) `SVLEN` and `END` from `INFO`.
#[inline]
pub fn parse_info<'a>(
    info: &'a [u8],
    parse_sv: bool,
    svlens: &mut Vec<i64>,
) -> io::Result<InfoFields<'a>> {
    svlens.clear();
    let mut level = 0;
    let mut seen_lv = false;
    let mut parent_snarl = None;
    let mut seen_ps = false;
    let mut end = None;

    if info.is_empty() || info == b"." {
        return Ok(InfoFields {
            level,
            parent_snarl,
            end,
        });
    }

    for tag in split_simd(info, b';') {
        if let Some(val) = tag.strip_prefix(b"LV=") {
            let first = match memchr(b',', val) {
                Some(c) => &val[..c],
                None => val,
            };
            level = parse_ascii(first).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid LV integer in VCF")
            })?;
            seen_lv = true;
            if !parse_sv && seen_ps {
                break;
            }
        } else if let Some(val) = tag.strip_prefix(b"PS=") {
            let first = match memchr(b',', val) {
                Some(c) => &val[..c],
                None => val,
            };
            if !first.is_empty() && first != b"." {
                parent_snarl = Some(first);
            }
            seen_ps = true;
            if !parse_sv && seen_lv {
                break;
            }
        } else if parse_sv && let Some(val) = tag.strip_prefix(b"SVLEN=") {
            svlens.extend(split_simd(val, b',').filter_map(parse_ascii::<i64>));
        } else if parse_sv && let Some(val) = tag.strip_prefix(b"END=") {
            end = parse_ascii(val);
        }
    }

    Ok(InfoFields {
        level,
        parent_snarl,
        end,
    })
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn apply_symbolic_sv(
    pos: u64,
    base_ref_len: usize,
    alt_idx: usize,
    svlens: &[i64],
    end: Option<u64>,
    ref_len: &mut usize,
    max_alt_len: &mut usize,
    max_indel_len: &mut usize,
) {
    let svlen_opt = svlens
        .get(alt_idx)
        .copied()
        .or_else(|| (svlens.len() == 1).then(|| svlens[0]));
    if let Some(svlen) = svlen_opt {
        let abs_svlen = usize::try_from(svlen.unsigned_abs()).unwrap_or(usize::MAX);
        *max_indel_len = (*max_indel_len).max(abs_svlen);
        *max_alt_len = (*max_alt_len).max(if svlen > 0 {
            base_ref_len.saturating_add(abs_svlen)
        } else {
            1
        });
    }
    if let Some(e) = end && e >= pos {
        *ref_len = (*ref_len).max(usize::try_from(e - pos + 1).unwrap_or(usize::MAX));
        if svlen_opt.is_none() {
            *max_indel_len = (*max_indel_len).max(usize::try_from(e - pos).unwrap_or(usize::MAX));
        }
    }
}

/// Computes `ref_len`, `max_alt_len`, `max_allele_len`, and `max_indel_len`.
/// When `need_alt` is `false` (only `-r` is active) and `end` is `None`, skips scanning `alt_field`.
#[inline]
pub fn compute_allele_lengths(
    pos: u64,
    ref_allele: &[u8],
    alt_field: &[u8],
    svlens: &[i64],
    end: Option<u64>,
    need_alt: bool,
) -> AlleleLengths {
    let base_ref_len = ref_allele.len();
    if !need_alt && end.is_none() {
        return AlleleLengths {
            ref_len: base_ref_len,
            max_alt_len: 0,
            max_allele_len: base_ref_len,
            max_indel_len: 0,
        };
    }

    let mut ref_len = base_ref_len;
    let mut max_alt_len = 0usize;
    let mut max_indel_len = 0usize;

    for (alt_idx, alt) in split_simd(alt_field, b',').enumerate() {
        if alt.is_empty() || alt == b"." || alt == b"*" {
            continue;
        }
        if !is_symbolic_allele(alt) {
            if need_alt {
                max_alt_len = max_alt_len.max(alt.len());
                max_indel_len = max_indel_len.max(alt.len().abs_diff(base_ref_len));
            }
            continue;
        }
        apply_symbolic_sv(
            pos,
            base_ref_len,
            alt_idx,
            svlens,
            end,
            &mut ref_len,
            &mut max_alt_len,
            &mut max_indel_len,
        );
    }

    AlleleLengths {
        ref_len,
        max_alt_len,
        max_allele_len: ref_len.max(max_alt_len),
        max_indel_len,
    }
}
