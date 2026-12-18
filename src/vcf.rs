use std::io::{self, Write};
use std::str::FromStr;

use memchr::{memchr, memchr_iter};
use rustc_hash::FxHashMap;

/// Lengths and multiplicity computed for a single VCF record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct AlleleLengths {
    pub ref_len: usize,
    pub max_alt_len: usize,
    pub max_allele_len: usize,
    pub max_indel_len: usize,
    pub num_alts: usize,
    pub total_alt_len: usize,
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

/// Relevant fields extracted from a single pass over the VCF `INFO` column.
#[derive(Debug, Clone, Copy, Default)]
pub struct InfoFields<'a> {
    pub level: i32,
    pub parent_snarl: Option<&'a [u8]>,
    pub end: Option<u64>,
    pub has_ac: bool,
    pub has_strip: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InfoNumber {
    A,
    R,
    Other,
}

#[derive(Debug, Clone)]
pub struct InfoSchema(FxHashMap<Box<[u8]>, InfoNumber>);

impl Default for InfoSchema {
    fn default() -> Self {
        Self(FxHashMap::from_iter([
            (Box::from(&b"AC"[..]), InfoNumber::A),
            (Box::from(&b"AF"[..]), InfoNumber::A),
            (Box::from(&b"AT"[..]), InfoNumber::R),
        ]))
    }
}

impl InfoSchema {
    pub fn observe_header_line(&mut self, line: &[u8]) {
        if let Some((id, num)) = parse_header_info(line) {
            self.0.insert(Box::from(id), num);
        }
    }

    #[inline]
    pub fn get(&self, id: &[u8]) -> InfoNumber {
        self.0.get(id).copied().unwrap_or(InfoNumber::Other)
    }
}

/// Extracts `(ID, Number)` from a `##INFO=<...>` VCF header line.
pub fn parse_header_info(line: &[u8]) -> Option<(&[u8], InfoNumber)> {
    let inner = line.strip_prefix(b"##INFO=<")?.trim_ascii_end();
    let inner = inner.strip_suffix(b">").unwrap_or(inner);
    let (mut id, mut num) = (None, InfoNumber::Other);
    for field in split_simd(inner, b',') {
        if let Some(val) = field.strip_prefix(b"ID=") {
            id = Some(val);
        } else if let Some(val) = field.strip_prefix(b"Number=") {
            num = match val {
                b"A" => InfoNumber::A,
                b"R" => InfoNumber::R,
                _ => InfoNumber::Other,
            };
        }
    }
    id.map(|k| (k, num))
}

#[inline]
fn parse_ascii<T: FromStr>(bytes: &[u8]) -> Option<T> {
    std::str::from_utf8(bytes).ok()?.parse().ok()
}

#[inline]
fn split_simd(bytes: &[u8], delim: u8) -> impl Iterator<Item = &[u8]> {
    let mut it = memchr_iter(delim, bytes);
    let (mut start, mut done) = (0usize, false);
    std::iter::from_fn(move || {
        if done { return None; }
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
fn find_tabs(trimmed: &[u8]) -> io::Result<([usize; 8], usize)> {
    let (mut tabs, mut n) = ([0usize; 8], 0usize);
    for idx in memchr_iter(b'\t', trimmed) {
        tabs[n] = idx;
        n += 1;
        if n == 8 { break; }
    }
    if n < 7 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "VCF record has fewer than 8 tab-delimited columns"));
    }
    Ok((tabs, n))
}

/// Returns `true` if `alt_field` may contain a symbolic allele (`<...>`).
#[inline]
pub fn alt_has_symbolic(alt_field: &[u8]) -> bool {
    memchr(b'<', alt_field).is_some()
}

/// Parses columns 0..8 of a VCF data line without touching genotypes (column 8+).
#[inline]
pub fn parse_vcf_fields(line: &[u8]) -> io::Result<VcfFields<'_>> {
    let trimmed = line.trim_ascii_end();
    let (t, n) = find_tabs(trimmed)?;
    let pos = parse_ascii(&trimmed[t[0] + 1..t[1]])
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid POS integer in VCF"))?;
    let id_bytes = &trimmed[t[1] + 1..t[2]];
    let info_end = if n == 8 { t[7] } else { trimmed.len() };
    Ok(VcfFields {
        chrom: &trimmed[..t[0]],
        pos,
        id: (!id_bytes.is_empty() && id_bytes != b".").then_some(id_bytes),
        ref_allele: &trimmed[t[2] + 1..t[3]],
        alt_field: &trimmed[t[3] + 1..t[4]],
        info: &trimmed[t[6] + 1..info_end],
    })
}

/// Single-pass scanner over `INFO` extracting `LV`, `PS`, optional `SVLEN`/`END`,
/// optional `AC`, and whether any tag matches `strip_info`.
#[inline]
pub fn parse_info_ext<'a>(
    info: &'a [u8],
    parse_sv: bool,
    need_ac: bool,
    strip_info: &[Box<[u8]>],
    svlens: &mut Vec<i64>,
    ac_out: &mut Vec<u32>,
) -> io::Result<InfoFields<'a>> {
    svlens.clear();
    if need_ac { ac_out.clear(); }
    let mut out = InfoFields::default();
    let (mut seen_lv, mut seen_ps) = (false, false);
    if info.is_empty() || info == b"." { return Ok(out); }

    for tag in split_simd(info, b';') {
        let eq_opt = memchr(b'=', tag);
        let key = eq_opt.map_or(tag, |eq| &tag[..eq]);
        if !strip_info.is_empty() && !out.has_strip && strip_info.iter().any(|s| s.as_ref() == key) {
            out.has_strip = true;
        }
        if let Some(eq) = eq_opt {
            let val = &tag[eq + 1..];
            match key {
                b"LV" => {
                    let first = memchr(b',', val).map_or(val, |c| &val[..c]);
                    out.level = parse_ascii(first)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid LV integer in VCF"))?;
                    seen_lv = true;
                }
                b"PS" => {
                    let first = memchr(b',', val).map_or(val, |c| &val[..c]);
                    if !first.is_empty() && first != b"." { out.parent_snarl = Some(first); }
                    seen_ps = true;
                }
                b"AC" if need_ac => {
                    out.has_ac = true;
                    for p in split_simd(val, b',') {
                        ac_out.push(if p == b"." { 0 } else { parse_ascii::<u32>(p).unwrap_or(1) });
                    }
                }
                b"SVLEN" if parse_sv => svlens.extend(split_simd(val, b',').filter_map(parse_ascii::<i64>)),
                b"END" if parse_sv => out.end = parse_ascii(val),
                _ => {}
            }
        }
        if !parse_sv && (!need_ac || out.has_ac) && (strip_info.is_empty() || out.has_strip) && seen_lv && seen_ps {
            break;
        }
    }
    Ok(out)
}

/// Parses `LV`, `PS`, and (when `parse_sv` is true) `SVLEN` and `END` from `INFO`.
#[inline]
pub fn parse_info<'a>(info: &'a [u8], parse_sv: bool, svlens: &mut Vec<i64>) -> io::Result<InfoFields<'a>> {
    parse_info_ext(info, parse_sv, false, &[], svlens, &mut Vec::new())
}

#[inline]
fn apply_symbolic_sv(pos: u64, base_ref_len: usize, alt_idx: usize, svlens: &[i64], end: Option<u64>, lens: &mut AlleleLengths) {
    let svlen_opt = svlens.get(alt_idx).copied().or_else(|| (svlens.len() == 1).then(|| svlens[0]));
    if let Some(svlen) = svlen_opt {
        let abs = usize::try_from(svlen.unsigned_abs()).unwrap_or(usize::MAX);
        lens.max_indel_len = lens.max_indel_len.max(abs);
        let alt_len = if svlen > 0 { base_ref_len.saturating_add(abs) } else { 1 };
        lens.max_alt_len = lens.max_alt_len.max(alt_len);
        lens.total_alt_len = lens.total_alt_len.saturating_add(alt_len);
    }
    if let Some(e) = end && e >= pos {
        lens.ref_len = lens.ref_len.max(usize::try_from(e - pos + 1).unwrap_or(usize::MAX));
        if svlen_opt.is_none() {
            lens.max_indel_len = lens.max_indel_len.max(usize::try_from(e - pos).unwrap_or(usize::MAX));
        }
    }
}

/// Computes allele lengths and multiplicity, optionally ignoring masked (`AC=0`) ALT alleles.
#[inline]
pub fn compute_allele_lengths_filtered(
    pos: u64,
    ref_allele: &[u8],
    alt_field: &[u8],
    svlens: &[i64],
    end: Option<u64>,
    need_alt: bool,
    keep_mask: Option<&[bool]>,
) -> AlleleLengths {
    let base_ref_len = ref_allele.len();
    let mut lens = AlleleLengths { ref_len: base_ref_len, max_allele_len: base_ref_len, ..Default::default() };
    if !need_alt && end.is_none() { return lens; }

    for (alt_idx, alt) in split_simd(alt_field, b',').enumerate() {
        if keep_mask.is_some_and(|m| !m.get(alt_idx).copied().unwrap_or(true))
            || alt.is_empty() || alt == b"." || alt == b"*"
        {
            continue;
        }
        lens.num_alts += 1;
        if alt.len() >= 2 && alt[0] == b'<' && alt[alt.len() - 1] == b'>' {
            apply_symbolic_sv(pos, base_ref_len, alt_idx, svlens, end, &mut lens);
        } else if need_alt {
            lens.max_alt_len = lens.max_alt_len.max(alt.len());
            lens.max_indel_len = lens.max_indel_len.max(alt.len().abs_diff(base_ref_len));
            lens.total_alt_len = lens.total_alt_len.saturating_add(alt.len());
        }
    }
    lens.max_allele_len = lens.ref_len.max(lens.max_alt_len);
    lens
}

#[inline]
pub fn compute_allele_lengths(pos: u64, ref_allele: &[u8], alt_field: &[u8], svlens: &[i64], end: Option<u64>, need_alt: bool) -> AlleleLengths {
    compute_allele_lengths_filtered(pos, ref_allele, alt_field, svlens, end, need_alt, None)
}

#[inline]
fn remap_gt_field(gt: &[u8], old_to_new: &[Option<u32>], out: &mut Vec<u8>) {
    let mut i = 0;
    while i < gt.len() {
        let mut sep = i;
        while sep < gt.len() && gt[sep] != b'/' && gt[sep] != b'|' { sep += 1; }
        let tok = &gt[i..sep];
        if tok == b"." || tok.is_empty() {
            out.extend_from_slice(tok);
        } else if let Some(new_opt) = parse_ascii::<usize>(tok).and_then(|idx| old_to_new.get(idx).copied()) {
            match new_opt {
                Some(new_idx) => { let _ = write!(out, "{new_idx}"); }
                None => out.push(b'.'),
            }
        } else {
            out.extend_from_slice(tok);
        }
        if sep < gt.len() { out.push(gt[sep]); }
        i = sep + 1;
    }
}

#[inline]
fn write_subset_csv(csv: &[u8], offset: usize, keep: &[bool], out: &mut Vec<u8>) {
    let mut first = true;
    for (i, val) in split_simd(csv, b',').enumerate() {
        if i < offset || keep.get(i - offset).copied().unwrap_or(true) {
            if !first { out.push(b','); }
            out.extend_from_slice(val);
            first = false;
        }
    }
}

/// Rewrites a kept VCF record line when stripping `INFO` tags and/or trimming `AC=0` ALT alleles.
pub fn rewrite_record_line(
    line: &[u8],
    strip_info: &[Box<[u8]>],
    keep_alts: Option<&[bool]>,
    schema: &InfoSchema,
    out: &mut Vec<u8>,
    old_to_new: &mut Vec<Option<u32>>,
) -> io::Result<(u64, u64)> {
    out.clear();
    let has_nl = line.ends_with(b"\n");
    let trimmed = line.trim_ascii_end();
    let (t, n_tabs) = find_tabs(trimmed)?;
    let (alt_start, alt_end, info_start) = (t[3] + 1, t[4], t[6] + 1);
    let info = &trimmed[info_start..if n_tabs == 8 { t[7] } else { trimmed.len() }];
    let tail_opt = (n_tabs == 8).then(|| &trimmed[t[7] + 1..]);

    let mut trimmed_alleles = 0u64;
    if let Some(keep) = keep_alts {
        out.extend_from_slice(&trimmed[..alt_start]);
        old_to_new.clear();
        old_to_new.push(Some(0));
        let (mut next_new, mut wrote_alt) = (1u32, false);
        for (i, alt) in split_simd(&trimmed[alt_start..alt_end], b',').enumerate() {
            if keep.get(i).copied().unwrap_or(false) {
                if wrote_alt { out.push(b','); }
                out.extend_from_slice(alt);
                old_to_new.push(Some(next_new));
                next_new += 1;
                wrote_alt = true;
            } else {
                old_to_new.push(None);
                trimmed_alleles += 1;
            }
        }
        if !wrote_alt { out.push(b'.'); }
        out.extend_from_slice(&trimmed[alt_end..info_start]);
    } else {
        out.extend_from_slice(&trimmed[..info_start]);
    }

    let mut stripped_bytes = 0u64;
    if info.is_empty() || info == b"." {
        out.extend_from_slice(info);
    } else {
        let mut wrote_tag = false;
        for tag in split_simd(info, b';') {
            let eq_opt = memchr(b'=', tag);
            let key = eq_opt.map_or(tag, |eq| &tag[..eq]);
            if strip_info.iter().any(|s| s.as_ref() == key) {
                stripped_bytes += (tag.len() + usize::from(wrote_tag || info.len() > tag.len())) as u64;
                continue;
            }
            if wrote_tag { out.push(b';'); }
            wrote_tag = true;
            if let (Some(keep), Some(eq)) = (keep_alts, eq_opt)
                && let num @ (InfoNumber::A | InfoNumber::R) = schema.get(key)
            {
                out.extend_from_slice(&tag[..=eq]);
                write_subset_csv(&tag[eq + 1..], usize::from(num == InfoNumber::R), keep, out);
            } else {
                out.extend_from_slice(tag);
            }
        }
        if !wrote_tag { out.push(b'.'); }
    }

    if let Some(tail) = tail_opt {
        if keep_alts.is_some()
            && let Some(fmt_tab) = memchr(b'\t', tail)
            && memchr(b':', &tail[..fmt_tab]).map_or(&tail[..fmt_tab], |c| &tail[..c]) == b"GT"
        {
            out.push(b'\t');
            out.extend_from_slice(&tail[..fmt_tab]);
            for sample in split_simd(&tail[fmt_tab + 1..], b'\t') {
                out.push(b'\t');
                let gt_end = memchr(b':', sample).unwrap_or(sample.len());
                remap_gt_field(&sample[..gt_end], old_to_new, out);
                out.extend_from_slice(&sample[gt_end..]);
            }
        } else {
            out.push(b'\t');
            out.extend_from_slice(tail);
        }
    }

    if has_nl { out.push(b'\n'); }
    Ok((stripped_bytes, trimmed_alleles))
}
