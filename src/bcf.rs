use std::io::{self, Write};

use memchr::memchr;
use rustc_hash::FxHashMap;

use crate::gzip::InputReader;

const BCF_FIXED_HEADER_LEN: usize = 9;
const BCF_FIXED_SHARED_LEN: usize = 24;
const BCF_STR_MISSING: u8 = 0x07;
const MAX_HEADER_PREALLOC: usize = 1024 * 1024;

/// Dictionary IDs in the shared BCF `BCF_DT_ID` table for `INFO/LV` and `INFO/PS`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct BcfHeaderIds {
    pub lv_id: Option<u32>,
    pub ps_id: Option<u32>,
}

/// Decoded filter-relevant fields from a single BCF2 shared block.
#[derive(Debug, Clone, Copy)]
pub struct BcfFilterFields<'a> {
    pub pos_0based: u64,
    pub id: &'a [u8],
    pub popped: bool,
    pub lv: i32,
    pub ps: Option<&'a [u8]>,
}

#[inline]
fn invalid_data(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

#[inline]
fn unexpected_eof(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::UnexpectedEof, msg)
}

/// Quote-aware lookup for `key=<value>` inside a structured VCF meta line body
/// (everything between `<` and `>`), ignoring matches inside quotes or as suffixes
/// of longer keys.
fn structured_field<'a>(body: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    let mut quoted = false;
    let mut escaped = false;
    let mut i = 0usize;
    while i < body.len() {
        let b = body[i];
        if quoted {
            if escaped {
                escaped = false;
            } else if b == b'\\' {
                escaped = true;
            } else if b == b'"' {
                quoted = false;
            }
            i += 1;
            continue;
        }
        if b == b'"' {
            quoted = true;
            i += 1;
            continue;
        }
        let at_boundary = i == 0 || body[i - 1] == b',';
        if at_boundary
            && body[i..].len() > key.len()
            && body[i..].starts_with(key)
            && body[i + key.len()] == b'='
        {
            let rest = &body[i + key.len() + 1..];
            let mut val_quoted = false;
            let mut val_escaped = false;
            let mut end = rest.len();
            for (j, &vb) in rest.iter().enumerate() {
                if val_quoted {
                    if val_escaped {
                        val_escaped = false;
                    } else if vb == b'\\' {
                        val_escaped = true;
                    } else if vb == b'"' {
                        val_quoted = false;
                    }
                } else if vb == b'"' {
                    val_quoted = true;
                } else if vb == b',' || vb == b'>' {
                    end = j;
                    break;
                }
            }
            return Some(&rest[..end]);
        }
        i += 1;
    }
    None
}

/// Extracts `BCF_DT_ID` dictionary indices for `INFO/LV` and `INFO/PS` from raw BCF header text.
/// Per BCFv2.2 §2.1 and htslib, `##FILTER`, `##INFO`, and `##FORMAT` share a single dictionary
/// with `PASS` pre-seeded at index `0`, while `##contig` uses a separate dictionary.
pub fn parse_bcf_header_ids(header_text: &[u8]) -> BcfHeaderIds {
    let mut end = header_text.len();
    while end > 0 && header_text[end - 1] == 0 {
        end -= 1;
    }
    let text = &header_text[..end];

    let mut dict: FxHashMap<&[u8], u32> = FxHashMap::default();
    dict.insert(b"PASS", 0);
    let mut next_idx = 1u32;
    let mut ids = BcfHeaderIds::default();

    for raw_line in text.split(|&b| b == b'\n') {
        let line = raw_line.trim_ascii_end();
        let (is_info, body) = if let Some(b) = line.strip_prefix(b"##INFO=<") {
            (true, b)
        } else if let Some(b) = line.strip_prefix(b"##FILTER=<") {
            (false, b)
        } else if let Some(b) = line.strip_prefix(b"##FORMAT=<") {
            (false, b)
        } else {
            continue;
        };
        let Some(id) = structured_field(body, b"ID") else {
            continue;
        };
        let explicit_idx = structured_field(body, b"IDX")
            .and_then(|v| std::str::from_utf8(v).ok())
            .and_then(|s| s.parse::<u32>().ok());
        let idx = if let Some(idx) = explicit_idx {
            dict.insert(id, idx);
            next_idx = next_idx.max(idx.saturating_add(1));
            idx
        } else if let Some(&existing) = dict.get(id) {
            existing
        } else {
            let assigned = next_idx;
            next_idx = next_idx.saturating_add(1);
            dict.insert(id, assigned);
            assigned
        };
        if is_info {
            if id == b"LV" && ids.lv_id.is_none() {
                ids.lv_id = Some(idx);
            } else if id == b"PS" && ids.ps_id.is_none() {
                ids.ps_id = Some(idx);
            }
        }
    }
    ids
}

#[inline]
fn validate_bcf_magic(hdr: &[u8]) -> io::Result<()> {
    if hdr.len() < 5 {
        return Err(unexpected_eof("truncated BCF header"));
    }
    if &hdr[0..3] != b"BCF" {
        return Err(invalid_data("invalid BCF magic bytes"));
    }
    if hdr[3] != 2 || (hdr[4] != 1 && hdr[4] != 2) {
        return Err(invalid_data("unsupported BCF version; only BCF 2.1 and 2.2 are supported"));
    }
    Ok(())
}

#[inline]
fn type_width(type_id: u8) -> io::Result<usize> {
    match type_id {
        0 => Ok(0),
        1 | 7 => Ok(1),
        2 => Ok(2),
        3 | 5 => Ok(4),
        4 => Ok(8),
        _ => Err(invalid_data("invalid BCF typed value type ID")),
    }
}

#[inline]
fn read_scalar_int(buf: &[u8], cur: &mut usize) -> io::Result<i64> {
    let Some(&desc) = buf.get(*cur) else {
        return Err(invalid_data("truncated BCF typed integer descriptor"));
    };
    *cur += 1;
    let type_id = desc & 0x0f;
    let count = desc >> 4;
    if count != 1 {
        return Err(invalid_data("expected scalar BCF integer"));
    }
    match type_id {
        1 => {
            let end = cur.checked_add(1).ok_or_else(|| invalid_data("BCF offset overflow"))?;
            let slice = buf.get(*cur..end).ok_or_else(|| invalid_data("truncated BCF INT8"))?;
            *cur = end;
            Ok(i64::from(slice[0] as i8))
        }
        2 => {
            let end = cur.checked_add(2).ok_or_else(|| invalid_data("BCF offset overflow"))?;
            let slice = buf.get(*cur..end).ok_or_else(|| invalid_data("truncated BCF INT16"))?;
            *cur = end;
            Ok(i64::from(i16::from_le_bytes([slice[0], slice[1]])))
        }
        3 => {
            let end = cur.checked_add(4).ok_or_else(|| invalid_data("BCF offset overflow"))?;
            let slice = buf.get(*cur..end).ok_or_else(|| invalid_data("truncated BCF INT32"))?;
            *cur = end;
            Ok(i64::from(i32::from_le_bytes(slice.try_into().unwrap())))
        }
        4 => {
            let end = cur.checked_add(8).ok_or_else(|| invalid_data("BCF offset overflow"))?;
            let slice = buf.get(*cur..end).ok_or_else(|| invalid_data("truncated BCF INT64"))?;
            *cur = end;
            Ok(i64::from_le_bytes(slice.try_into().unwrap()))
        }
        _ => Err(invalid_data("expected integer type in BCF record")),
    }
}

#[inline]
fn read_typed<'a>(buf: &'a [u8], cur: &mut usize) -> io::Result<(u8, usize, &'a [u8])> {
    let Some(&desc) = buf.get(*cur) else {
        return Err(invalid_data("truncated BCF typed descriptor"));
    };
    *cur += 1;
    let type_id = desc & 0x0f;
    let width = type_width(type_id)?;
    let mut count = (desc >> 4) as usize;
    if count == 15 {
        let len_i64 = read_scalar_int(buf, cur)?;
        count = usize::try_from(len_i64)
            .map_err(|_| invalid_data("negative or overflowing BCF vector length"))?;
    }
    let byte_len = count
        .checked_mul(width)
        .ok_or_else(|| invalid_data("BCF vector byte length overflow"))?;
    let end = cur
        .checked_add(byte_len)
        .ok_or_else(|| invalid_data("BCF offset overflow"))?;
    let slice = buf
        .get(*cur..end)
        .ok_or_else(|| invalid_data("truncated BCF typed value"))?;
    *cur = end;
    Ok((type_id, count, slice))
}

#[inline]
fn trim_trailing_nul(mut s: &[u8]) -> &[u8] {
    while s.last() == Some(&0) {
        s = &s[..s.len() - 1];
    }
    s
}

#[inline]
fn read_bcf_id<'a>(buf: &'a [u8], cur: &mut usize) -> io::Result<&'a [u8]> {
    let (type_id, _, slice) = read_typed(buf, cur)?;
    if type_id != 7 && type_id != 0 {
        return Err(invalid_data("expected string type for BCF ID"));
    }
    let trimmed = trim_trailing_nul(slice);
    // htslib stores missing ID (".") as empty CHAR; normalize to "." to match VCF PS=. lookup.
    if trimmed.is_empty() || trimmed == [BCF_STR_MISSING] {
        Ok(b".")
    } else {
        Ok(trimmed)
    }
}

#[inline]
fn read_bcf_allele_len(buf: &[u8], cur: &mut usize) -> io::Result<usize> {
    let (type_id, _, slice) = read_typed(buf, cur)?;
    if type_id != 7 && type_id != 0 {
        return Err(invalid_data("expected string type for BCF allele"));
    }
    let trimmed = trim_trailing_nul(slice);
    if trimmed == [BCF_STR_MISSING] {
        Ok(1)
    } else {
        Ok(trimmed.len())
    }
}

#[inline]
fn decode_info_key(buf: &[u8], cur: &mut usize) -> io::Result<u32> {
    let v = read_scalar_int(buf, cur)?;
    u32::try_from(v).map_err(|_| invalid_data("invalid BCF INFO dictionary key"))
}

#[inline]
fn decode_lv_value(type_id: u8, count: usize, slice: &[u8]) -> io::Result<i32> {
    // Match htslib/VCF behavior: missing LV passes every -l threshold.
    if type_id == 0 || count == 0 {
        return Ok(i32::MIN);
    }
    match type_id {
        1 => {
            let v = slice[0] as i8;
            Ok(if v == i8::MIN || v == i8::MIN + 1 {
                i32::MIN
            } else {
                i32::from(v)
            })
        }
        2 => {
            let v = i16::from_le_bytes([slice[0], slice[1]]);
            Ok(if v == i16::MIN || v == i16::MIN + 1 {
                i32::MIN
            } else {
                i32::from(v)
            })
        }
        3 => {
            let v = i32::from_le_bytes(slice[0..4].try_into().unwrap());
            Ok(if v == i32::MIN || v == i32::MIN + 1 {
                i32::MIN
            } else {
                v
            })
        }
        4 => {
            let v = i64::from_le_bytes(slice[0..8].try_into().unwrap());
            if v == i64::MIN || v == i64::MIN + 1 {
                Ok(i32::MIN)
            } else {
                i32::try_from(v).map_err(|_| invalid_data("BCF LV integer overflows i32"))
            }
        }
        _ => Err(invalid_data("expected integer type for BCF INFO/LV")),
    }
}

#[inline]
fn decode_ps_value(type_id: u8, slice: &[u8]) -> io::Result<Option<&[u8]>> {
    if type_id == 0 {
        return Ok(None);
    }
    if type_id != 7 {
        return Err(invalid_data("expected string type for BCF INFO/PS"));
    }
    let trimmed = trim_trailing_nul(slice);
    if trimmed.is_empty() {
        return Ok(None);
    }
    let first = match memchr(b',', trimmed) {
        Some(c) => &trimmed[..c],
        None => trimmed,
    };
    if first.is_empty() {
        Ok(None)
    } else if first == [BCF_STR_MISSING] {
        Ok(Some(b"."))
    } else {
        Ok(Some(first))
    }
}

/// Decodes filter-relevant fields from a BCF2 record's `shared` slice (`l_shared` bytes).
/// Short-circuits before scanning `FILTER` and `INFO` whenever a site is popped by length limits.
#[inline]
pub fn parse_bcf_filter_fields<'a>(
    shared: &'a [u8],
    ids: BcfHeaderIds,
    max_ref_length: usize,
    max_allele_length: usize,
    need_ps: bool,
) -> io::Result<BcfFilterFields<'a>> {
    if shared.len() < BCF_FIXED_SHARED_LEN {
        return Err(invalid_data("BCF record shared block shorter than 24 bytes"));
    }
    let pos_0based = i32::from_le_bytes(shared[4..8].try_into().unwrap()).max(0) as u64;
    let n_info = u16::from_le_bytes([shared[16], shared[17]]) as usize;
    let n_allele = u16::from_le_bytes([shared[18], shared[19]]) as usize;

    let mut cur = BCF_FIXED_SHARED_LEN;
    let id = read_bcf_id(shared, &mut cur)?;

    let need_alt = max_allele_length != usize::MAX;
    let (ref_len, mut max_len) = if n_allele >= 1 {
        let rlen = read_bcf_allele_len(shared, &mut cur)?;
        let mlen = if n_allele == 1 { rlen.max(1) } else { rlen };
        (rlen, mlen)
    } else {
        (0, 0)
    };
    for _ in 1..n_allele {
        if need_alt {
            max_len = max_len.max(read_bcf_allele_len(shared, &mut cur)?);
        } else {
            let _ = read_typed(shared, &mut cur)?;
        }
    }

    if max_len > max_allele_length || ref_len > max_ref_length {
        return Ok(BcfFilterFields {
            pos_0based,
            id,
            popped: true,
            lv: 0,
            ps: None,
        });
    }

    let want_lv = ids.lv_id;
    let want_ps = if need_ps { ids.ps_id } else { None };
    if want_lv.is_none() && want_ps.is_none() {
        return Ok(BcfFilterFields {
            pos_0based,
            id,
            popped: false,
            lv: 0,
            ps: None,
        });
    }

    // Skip FILTER vector.
    let _ = read_typed(shared, &mut cur)?;

    let mut lv = 0i32;
    let mut ps: Option<&'a [u8]> = None;
    let mut found_lv = want_lv.is_none();
    let mut found_ps = want_ps.is_none();
    for _ in 0..n_info {
        if found_lv && found_ps {
            break;
        }
        let key = decode_info_key(shared, &mut cur)?;
        let (val_type, val_count, val_slice) = read_typed(shared, &mut cur)?;
        if !found_lv && want_lv == Some(key) {
            lv = decode_lv_value(val_type, val_count, val_slice)?;
            found_lv = true;
        } else if !found_ps && want_ps == Some(key) {
            ps = decode_ps_value(val_type, val_slice)?;
            found_ps = true;
        }
    }

    Ok(BcfFilterFields {
        pos_0based,
        id,
        popped: false,
        lv,
        ps,
    })
}

/// Decodes only `ID` and `INFO/PS` from a BCF2 record's `shared` slice (used in two-pass pass 2
/// for non-kept, non-popped sites).
#[inline]
pub fn parse_bcf_id_and_ps(
    shared: &[u8],
    ps_id: Option<u32>,
) -> io::Result<(&[u8], Option<&[u8]>)> {
    if shared.len() < BCF_FIXED_SHARED_LEN {
        return Err(invalid_data("BCF record shared block shorter than 24 bytes"));
    }
    let n_info = u16::from_le_bytes([shared[16], shared[17]]) as usize;
    let n_allele = u16::from_le_bytes([shared[18], shared[19]]) as usize;

    let mut cur = BCF_FIXED_SHARED_LEN;
    let id = read_bcf_id(shared, &mut cur)?;
    let Some(target_ps) = ps_id else {
        return Ok((id, None));
    };

    for _ in 0..n_allele {
        let _ = read_typed(shared, &mut cur)?;
    }
    // Skip FILTER vector.
    let _ = read_typed(shared, &mut cur)?;

    for _ in 0..n_info {
        let key = decode_info_key(shared, &mut cur)?;
        let (val_type, _, val_slice) = read_typed(shared, &mut cur)?;
        if key == target_ps {
            return Ok((id, decode_ps_value(val_type, val_slice)?));
        }
    }
    Ok((id, None))
}

#[inline]
fn record_total_len(hdr8: &[u8]) -> io::Result<(usize, usize)> {
    let l_shared = u32::from_le_bytes([hdr8[0], hdr8[1], hdr8[2], hdr8[3]]) as usize;
    let l_indiv = u32::from_le_bytes([hdr8[4], hdr8[5], hdr8[6], hdr8[7]]) as usize;
    if l_shared < BCF_FIXED_SHARED_LEN {
        return Err(invalid_data("BCF record l_shared smaller than 24 bytes"));
    }
    let total = 8usize
        .checked_add(l_shared)
        .and_then(|n| n.checked_add(l_indiv))
        .ok_or_else(|| invalid_data("BCF record length overflow"))?;
    Ok((l_shared, total))
}

enum FrameState {
    Header {
        buf: Vec<u8>,
        total_len: Option<usize>,
    },
    Records {
        ids: BcfHeaderIds,
        pending_total: Option<usize>,
        pending_shared: usize,
    },
}

/// Streams decompressed BCF2 chunks, writes the header verbatim (`9 + l_text` bytes),
/// invokes `keep(ids, shared)` on each record without copying `l_indiv`, and coalesces
/// consecutive kept records into batched `writer.write_all` calls. Reuses `scratch`
/// across calls so two-pass filtering does not double-allocate peak memory for mega-records.
pub fn filter_bcf_to<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    scratch: &mut Vec<u8>,
    mut keep: impl FnMut(BcfHeaderIds, &[u8]) -> io::Result<bool>,
) -> io::Result<()> {
    scratch.clear();
    let mut state = FrameState::Header {
        buf: Vec::with_capacity(64 * 1024),
        total_len: None,
    };

    reader.for_each_chunk(|chunk| {
        let mut pos = 0usize;
        while pos < chunk.len() {
            match &mut state {
                FrameState::Header { buf, total_len } => {
                    if total_len.is_none() {
                        let need = BCF_FIXED_HEADER_LEN - buf.len();
                        let take = need.min(chunk.len() - pos);
                        buf.extend_from_slice(&chunk[pos..pos + take]);
                        pos += take;
                        if buf.len() < BCF_FIXED_HEADER_LEN {
                            break;
                        }
                        validate_bcf_magic(buf)?;
                        let l_text =
                            u32::from_le_bytes([buf[5], buf[6], buf[7], buf[8]]) as usize;
                        let end = BCF_FIXED_HEADER_LEN
                            .checked_add(l_text)
                            .ok_or_else(|| invalid_data("BCF header l_text overflow"))?;
                        let cap_extra = l_text.min(MAX_HEADER_PREALLOC);
                        buf.reserve(cap_extra.saturating_sub(buf.capacity().saturating_sub(buf.len())));
                        *total_len = Some(end);
                    }
                    let hdr_end = total_len.unwrap();
                    let need = hdr_end - buf.len();
                    let take = need.min(chunk.len() - pos);
                    buf.extend_from_slice(&chunk[pos..pos + take]);
                    pos += take;
                    if buf.len() < hdr_end {
                        break;
                    }
                    writer.write_all(buf)?;
                    let ids = parse_bcf_header_ids(&buf[BCF_FIXED_HEADER_LEN..hdr_end]);
                    state = FrameState::Records {
                        ids,
                        pending_total: None,
                        pending_shared: 0,
                    };
                }
                FrameState::Records {
                    ids,
                    pending_total,
                    pending_shared,
                } => {
                    let ids = *ids;
                    // Finish any record that straddled the previous chunk boundary.
                    if !scratch.is_empty() {
                        if pending_total.is_none() {
                            let need = 8 - scratch.len();
                            let take = need.min(chunk.len() - pos);
                            scratch.extend_from_slice(&chunk[pos..pos + take]);
                            pos += take;
                            if scratch.len() < 8 {
                                break;
                            }
                            let (l_shared, total) = record_total_len(&scratch[0..8])?;
                            *pending_shared = l_shared;
                            *pending_total = Some(total);
                        }
                        let total = pending_total.unwrap();
                        let need = total - scratch.len();
                        let take = need.min(chunk.len() - pos);
                        scratch.extend_from_slice(&chunk[pos..pos + take]);
                        pos += take;
                        if scratch.len() < total {
                            break;
                        }
                        let shared = &scratch[8..8 + *pending_shared];
                        if keep(ids, shared)? {
                            writer.write_all(scratch)?;
                        }
                        scratch.clear();
                        *pending_total = None;
                        *pending_shared = 0;
                    }

                    // Zero-copy fast path for complete records inside `chunk`, coalescing kept runs.
                    let mut run_start: Option<usize> = None;
                    while chunk.len() - pos >= 8 {
                        let (l_shared, total) = record_total_len(&chunk[pos..pos + 8])?;
                        if chunk.len() - pos < total {
                            break;
                        }
                        let shared = &chunk[pos + 8..pos + 8 + l_shared];
                        if keep(ids, shared)? {
                            if run_start.is_none() {
                                run_start = Some(pos);
                            }
                        } else if let Some(rs) = run_start.take() {
                            writer.write_all(&chunk[rs..pos])?;
                        }
                        pos += total;
                    }
                    if let Some(rs) = run_start {
                        writer.write_all(&chunk[rs..pos])?;
                    }
                    if pos < chunk.len() {
                        scratch.extend_from_slice(&chunk[pos..]);
                        if scratch.len() >= 8 {
                            let (l_shared, total) = record_total_len(&scratch[0..8])?;
                            *pending_shared = l_shared;
                            *pending_total = Some(total);
                        }
                        pos = chunk.len();
                    }
                }
            }
        }
        Ok(())
    })?;

    let res = match state {
        FrameState::Header { .. } => Err(unexpected_eof("truncated BCF header")),
        FrameState::Records { .. } if !scratch.is_empty() => {
            Err(unexpected_eof("truncated BCF record"))
        }
        FrameState::Records { .. } => Ok(()),
    };
    scratch.clear();
    res
}

/// Scans every BCF2 record in pass 1 without writing output.
pub fn for_each_bcf_record(
    reader: &mut InputReader<'_>,
    scratch: &mut Vec<u8>,
    mut f: impl FnMut(BcfHeaderIds, &[u8]) -> io::Result<()>,
) -> io::Result<()> {
    filter_bcf_to(reader, &mut io::sink(), scratch, |ids, shared| {
        f(ids, shared)?;
        Ok(false)
    })
}
