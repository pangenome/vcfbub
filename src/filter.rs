use std::hash::BuildHasher;
use std::io::{self, Write};
use std::path::Path;

use memchr::{memchr, memchr_iter};
use rustc_hash::{FxBuildHasher, FxHashSet};

use crate::gzip::InputReader;
use crate::vcf::{compute_ref_and_max_allele, parse_lv, parse_ps, parse_vcf_fields};

const FLAG_KEEP: u8 = 1;
const FLAG_POPPED: u8 = 2;

#[derive(Debug, Clone, Copy)]
pub struct FilterConfig {
    pub max_level: i32,
    pub max_ref_length: usize,
    pub max_allele_length: usize,
    pub threads: usize,
    pub debug: bool,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            max_level: i32::MAX,
            max_ref_length: usize::MAX,
            max_allele_length: usize::MAX,
            threads: 1,
            debug: false,
        }
    }
}

#[inline]
fn log_popped(id: &[u8], pos: u64) {
    eprintln!(
        "popped {} {}",
        String::from_utf8_lossy(id),
        pos.saturating_sub(1)
    );
}

fn for_each_line(
    reader: &mut InputReader<'_>,
    scratch: &mut Vec<u8>,
    mut f: impl FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    filter_lines_to(reader, &mut io::sink(), scratch, |line| {
        f(line)?;
        Ok(false)
    })
}

const PASS_LINE: &[u8] = b"##FILTER=<ID=PASS,Description=\"All filters passed\">\n";

/// Rewrites the meta-information lines the way htslib (vcfbub 0.1.2) wrote them:
/// the standard PASS filter second, then the input lines without any PASS filter,
/// without repeats of a structured line's key and ID, and without exact repeats.
pub fn normalize_header(header: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(header.len() + PASS_LINE.len());
    let mut seen_id: FxHashSet<(&[u8], &[u8])> = FxHashSet::default();
    let mut seen_line: FxHashSet<&[u8]> = FxHashSet::default();
    let mut lines = header.split_inclusive(|&b| b == b'\n').peekable();
    if let Some(first) = lines.next_if(|l| l.starts_with(b"##fileformat=")) {
        out.extend_from_slice(first);
    }
    out.extend_from_slice(PASS_LINE);
    for line in lines {
        let Some(meta) = line.strip_prefix(b"##") else {
            out.extend_from_slice(line);
            continue;
        };
        let text = meta.trim_ascii_end();
        let Some(eq) = memchr(b'=', text) else {
            out.extend_from_slice(line);
            continue;
        };
        let (key, value) = (&text[..eq], &text[eq + 1..]);
        let keep = match value.strip_prefix(b"<").and_then(structured_id) {
            Some(id) => !(key == b"FILTER" && id == b"PASS") && seen_id.insert((key, id)),
            None if value.starts_with(b"<") => true,
            None => seen_line.insert(text),
        };
        if keep {
            out.extend_from_slice(line);
        }
    }
    out
}

/// The `ID` of a structured meta line body such as `ID=LV,Number=1,...>`,
/// skipping `,ID=` inside quoted values.
fn structured_id(body: &[u8]) -> Option<&[u8]> {
    let mut quoted = false;
    let at = (0..body.len()).find(|&i| {
        let found = !quoted && (i == 0 || body[i - 1] == b',') && body[i..].starts_with(b"ID=");
        if body[i] == b'"' {
            quoted = !quoted;
        }
        found
    })? + 3;
    let rest = &body[at..];
    let end = rest
        .iter()
        .position(|&b| b == b',' || b == b'>')
        .unwrap_or(rest.len());
    Some(&rest[..end])
}

/// Streams the input to `keep` one data line at a time and writes the lines it keeps.
/// Header lines are collected and written once, normalized like htslib, before the
/// first data line. The last line gets a newline if the input lacks one.
fn filter_lines_to<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    scratch: &mut Vec<u8>,
    mut keep: impl FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<()> {
    let mut header: Option<Vec<u8>> = Some(Vec::new());
    // Returns true if `line` is a data line for `keep`; header lines are consumed here.
    let mut header_line = |line: &[u8], writer: &mut W| -> io::Result<bool> {
        let Some(h) = header.as_mut() else {
            return Ok(true);
        };
        if line.starts_with(b"##") {
            h.extend_from_slice(line);
            return Ok(false);
        }
        if h.is_empty() && line.starts_with(b"BCF") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BCF input is not supported; convert it with `bcftools view -Ov`",
            ));
        }
        writer.write_all(&normalize_header(h))?;
        header = None;
        if line[0] == b'#' {
            writer.write_all(line)?;
            return Ok(false);
        }
        Ok(true)
    };
    scratch.clear();
    reader.for_each_chunk(|chunk| {
        let mut start = 0;
        if !scratch.is_empty() {
            if let Some(nl) = memchr(b'\n', chunk) {
                scratch.extend_from_slice(&chunk[..=nl]);
                if header_line(scratch, writer)? && keep(scratch)? {
                    writer.write_all(scratch)?;
                }
                scratch.clear();
                start = nl + 1;
            } else {
                scratch.extend_from_slice(chunk);
                return Ok(());
            }
        }
        let base = start;
        let mut run_start: Option<usize> = None;
        for nl in memchr_iter(b'\n', &chunk[base..]) {
            let abs_nl = base + nl;
            let line = &chunk[start..=abs_nl];
            // Header lines come before any run of kept data lines, so none is pending here.
            if header_line(line, writer)? && keep(line)? {
                if run_start.is_none() {
                    run_start = Some(start);
                }
            } else if let Some(rs) = run_start.take() {
                writer.write_all(&chunk[rs..start])?;
            }
            start = abs_nl + 1;
        }
        if let Some(rs) = run_start {
            writer.write_all(&chunk[rs..start])?;
        }
        if start < chunk.len() {
            scratch.extend_from_slice(&chunk[start..]);
        }
        Ok(())
    })?;
    // Like htslib, end the last line (data or header) with a newline.
    if !scratch.is_empty() && !scratch.ends_with(b"\n") {
        scratch.push(b'\n');
    }
    if !scratch.is_empty() && header_line(scratch, writer)? && keep(scratch)? {
        writer.write_all(scratch)?;
    }
    if let Some(h) = header.take().filter(|h| !h.is_empty()) {
        writer.write_all(&normalize_header(&h))?;
    }
    scratch.clear();
    Ok(())
}

/// Runs the two-pass bubble filter matching `vcfbub 0.1.2`.
pub fn run_two_pass<W: Write>(
    input_path: &Path,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let need_alt = config.max_allele_length != usize::MAX;
    let threads = config.threads.max(1);
    let mut flags: Vec<u8> = Vec::new();
    let mut popped_bubbles: FxHashSet<Box<[u8]>> = FxHashSet::default();
    let mut scratch = Vec::new();

    let mut r1 = InputReader::from_path(input_path, threads)?;
    for_each_line(&mut r1, &mut scratch, |line| {
        if line[0] == b'#' {
            return Ok(());
        }
        let fields = parse_vcf_fields(line)?;
        let level = parse_lv(fields.info)?;
        let (ref_length, max_length) =
            compute_ref_and_max_allele(fields.ref_allele, fields.alt_field, need_alt);

        if max_length > config.max_allele_length || ref_length > config.max_ref_length {
            if config.debug {
                log_popped(fields.id, fields.pos);
            }
            popped_bubbles.insert(Box::from(fields.id));
            flags.push(FLAG_POPPED);
        } else {
            flags.push(u8::from(level <= config.max_level));
        }
        Ok(())
    })?;

    let no_popped = popped_bubbles.is_empty();
    let mut idx2 = 0usize;

    let mut r2 = InputReader::from_path(input_path, threads)?;
    filter_lines_to(&mut r2, writer, &mut scratch, |line| {
        if line[0] == b'#' {
            return Ok(true);
        }
        let f = flags[idx2];
        idx2 += 1;

        if f & FLAG_KEEP != 0 {
            return Ok(true);
        }
        if (f & FLAG_POPPED != 0) || no_popped {
            return Ok(false);
        }
        let fields = parse_vcf_fields(line)?;
        Ok(parse_ps(fields.info).is_some_and(|ps| popped_bubbles.contains(ps))
            && !popped_bubbles.contains(fields.id))
    })?;

    writer.flush()
}

/// Runs single-pass streaming filtering matching `vcfbub 0.1.2`
/// (assumes parent snarls precede their children).
pub fn run_streaming<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let need_alt = config.max_allele_length != usize::MAX;
    let mut popped_bubbles: FxHashSet<Box<[u8]>> = FxHashSet::default();
    // Hashes of the PS of records dropped by -l and of the IDs of rescued records:
    // if one of these IDs is popped later, the two-pass mode would decide differently.
    let mut dropped_parents: FxHashSet<u64> = FxHashSet::default();
    let mut rescued_ids: FxHashSet<u64> = FxHashSet::default();
    let mut late_pops = 0usize;
    let mut scratch = Vec::new();

    filter_lines_to(reader, writer, &mut scratch, |line| {
        if line[0] == b'#' {
            return Ok(true);
        }
        let fields = parse_vcf_fields(line)?;
        let (ref_length, max_length) =
            compute_ref_and_max_allele(fields.ref_allele, fields.alt_field, need_alt);

        if max_length > config.max_allele_length || ref_length > config.max_ref_length {
            if config.debug {
                log_popped(fields.id, fields.pos);
            }
            let h = FxBuildHasher.hash_one(fields.id);
            if dropped_parents.contains(&h) || rescued_ids.contains(&h) {
                late_pops += 1;
            }
            popped_bubbles.insert(Box::from(fields.id));
            return Ok(false);
        }

        let level = parse_lv(fields.info)?;
        if level <= config.max_level {
            return Ok(true);
        }
        let Some(ps) = parse_ps(fields.info) else {
            return Ok(false);
        };
        if !popped_bubbles.contains(ps) {
            dropped_parents.insert(FxBuildHasher.hash_one(ps));
            return Ok(false);
        }
        if popped_bubbles.contains(fields.id) {
            return Ok(false);
        }
        rescued_ids.insert(FxBuildHasher.hash_one(fields.id));
        Ok(true)
    })?;

    if late_pops > 0 {
        eprintln!(
            "[vcfbub] warning: {late_pops} popped snarl IDs came after records that depend on them; \
             the --streaming output may differ from the default two-pass mode, rerun it on a file \
             without --streaming"
        );
    }
    writer.flush()
}
