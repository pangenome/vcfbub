use std::hash::BuildHasher;
use std::io::{self, Write};
use std::path::Path;

use memchr::{memchr, memchr_iter};
use rustc_hash::{FxBuildHasher, FxHashSet};

use crate::bcf::{filter_bcf_to, for_each_bcf_record, parse_bcf_filter_fields, parse_bcf_id_and_ps};
use crate::gzip::{InputFormat, InputReader};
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
fn log_popped(id: &[u8], pos_0based: u64) {
    eprintln!("popped {} {}", String::from_utf8_lossy(id), pos_0based);
}

struct TwoPassState {
    flags: Vec<u8>,
    popped_bubbles: FxHashSet<Box<[u8]>>,
}

impl TwoPassState {
    fn new() -> Self {
        Self {
            flags: Vec::new(),
            popped_bubbles: FxHashSet::default(),
        }
    }

    #[inline]
    fn record_pass1(
        &mut self,
        pos_0based: u64,
        id: &[u8],
        popped: bool,
        level: i32,
        config: &FilterConfig,
    ) {
        if popped {
            if config.debug {
                log_popped(id, pos_0based);
            }
            self.popped_bubbles.insert(Box::from(id));
            self.flags.push(FLAG_POPPED);
        } else {
            self.flags.push(u8::from(level <= config.max_level));
        }
    }

    #[inline]
    fn keep_pass2<'a>(
        &self,
        flag: u8,
        lookup: impl FnOnce() -> io::Result<(&'a [u8], Option<&'a [u8]>)>,
    ) -> io::Result<bool> {
        if flag & FLAG_KEEP != 0 {
            return Ok(true);
        }
        if (flag & FLAG_POPPED != 0) || self.popped_bubbles.is_empty() {
            return Ok(false);
        }
        let (id, ps) = lookup()?;
        Ok(ps.is_some_and(|p| self.popped_bubbles.contains(p)) && !self.popped_bubbles.contains(id))
    }
}

struct StreamingState {
    popped_bubbles: FxHashSet<Box<[u8]>>,
    // Hashes of the PS of records dropped by -l and of the IDs of rescued records:
    // if one of these IDs is popped later, the two-pass mode would decide differently.
    dropped_parents: FxHashSet<u64>,
    rescued_ids: FxHashSet<u64>,
    late_pops: usize,
}

impl StreamingState {
    fn new() -> Self {
        Self {
            popped_bubbles: FxHashSet::default(),
            dropped_parents: FxHashSet::default(),
            rescued_ids: FxHashSet::default(),
            late_pops: 0,
        }
    }

    #[inline]
    fn keep(
        &mut self,
        pos_0based: u64,
        id: &[u8],
        popped: bool,
        level: i32,
        ps: Option<&[u8]>,
        config: &FilterConfig,
    ) -> bool {
        if popped {
            if config.debug {
                log_popped(id, pos_0based);
            }
            let h = FxBuildHasher.hash_one(id);
            if self.dropped_parents.contains(&h) || self.rescued_ids.contains(&h) {
                self.late_pops += 1;
            }
            self.popped_bubbles.insert(Box::from(id));
            return false;
        }
        if level <= config.max_level {
            return true;
        }
        let Some(ps) = ps else {
            return false;
        };
        if !self.popped_bubbles.contains(ps) {
            self.dropped_parents.insert(FxBuildHasher.hash_one(ps));
            return false;
        }
        if self.popped_bubbles.contains(id) {
            return false;
        }
        self.rescued_ids.insert(FxBuildHasher.hash_one(id));
        true
    }

    fn warn_if_late_pops(&self) {
        if self.late_pops > 0 {
            eprintln!(
                "[vcfbub] warning: {} popped snarl IDs came after records that depend on them; \
                 the --streaming output may differ from the default two-pass mode, rerun it on a file \
                 without --streaming",
                self.late_pops
            );
        }
    }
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

/// Runs the two-pass bubble filter matching `vcfbub 0.1.2` (VCF or BCF2, format-preserving).
pub fn run_two_pass<W: Write>(
    input_path: &Path,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let threads = config.threads.max(1);
    let mut r1 = InputReader::from_path(input_path, threads)?;
    match r1.peek_format()? {
        InputFormat::Vcf => run_two_pass_vcf(&mut r1, input_path, writer, config),
        InputFormat::Bcf => run_two_pass_bcf(&mut r1, input_path, writer, config),
    }
}

fn run_two_pass_vcf<W: Write>(
    r1: &mut InputReader<'_>,
    input_path: &Path,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let need_alt = config.max_allele_length != usize::MAX;
    let threads = config.threads.max(1);
    let mut state = TwoPassState::new();
    let mut scratch = Vec::new();

    for_each_line(r1, &mut scratch, |line| {
        if line[0] == b'#' {
            return Ok(());
        }
        let fields = parse_vcf_fields(line)?;
        let level = parse_lv(fields.info)?;
        let (ref_length, max_length) =
            compute_ref_and_max_allele(fields.ref_allele, fields.alt_field, need_alt);
        let popped = max_length > config.max_allele_length || ref_length > config.max_ref_length;
        state.record_pass1(
            fields.pos.saturating_sub(1),
            fields.id,
            popped,
            level,
            config,
        );
        Ok(())
    })?;

    let mut idx2 = 0usize;
    let mut r2 = InputReader::from_path(input_path, threads)?;
    filter_lines_to(&mut r2, writer, &mut scratch, |line| {
        if line[0] == b'#' {
            return Ok(true);
        }
        let f = state.flags[idx2];
        idx2 += 1;
        state.keep_pass2(f, || {
            let fields = parse_vcf_fields(line)?;
            Ok((fields.id, parse_ps(fields.info)))
        })
    })?;

    writer.flush()
}

fn run_two_pass_bcf<W: Write>(
    r1: &mut InputReader<'_>,
    input_path: &Path,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let threads = config.threads.max(1);
    let mut state = TwoPassState::new();
    let mut scratch = Vec::new();

    for_each_bcf_record(r1, &mut scratch, |ids, shared| {
        let fields = parse_bcf_filter_fields(
            shared,
            ids,
            config.max_ref_length,
            config.max_allele_length,
            false,
        )?;
        state.record_pass1(
            fields.pos_0based,
            fields.id,
            fields.popped,
            fields.lv,
            config,
        );
        Ok(())
    })?;

    let mut idx2 = 0usize;
    let mut r2 = InputReader::from_path(input_path, threads)?;
    filter_bcf_to(&mut r2, writer, &mut scratch, |ids, shared| {
        let f = state.flags[idx2];
        idx2 += 1;
        state.keep_pass2(f, || parse_bcf_id_and_ps(shared, ids.ps_id))
    })?;

    writer.flush()
}

/// Runs single-pass streaming filtering matching `vcfbub 0.1.2` (VCF or BCF2, format-preserving;
/// assumes parent snarls precede their children).
pub fn run_streaming<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    match reader.peek_format()? {
        InputFormat::Vcf => run_streaming_vcf(reader, writer, config),
        InputFormat::Bcf => run_streaming_bcf(reader, writer, config),
    }
}

fn run_streaming_vcf<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let need_alt = config.max_allele_length != usize::MAX;
    let mut state = StreamingState::new();
    let mut scratch = Vec::new();

    filter_lines_to(reader, writer, &mut scratch, |line| {
        if line[0] == b'#' {
            return Ok(true);
        }
        let fields = parse_vcf_fields(line)?;
        let (ref_length, max_length) =
            compute_ref_and_max_allele(fields.ref_allele, fields.alt_field, need_alt);
        let popped = max_length > config.max_allele_length || ref_length > config.max_ref_length;
        if popped {
            return Ok(state.keep(
                fields.pos.saturating_sub(1),
                fields.id,
                true,
                0,
                None,
                config,
            ));
        }
        let level = parse_lv(fields.info)?;
        let ps = if level > config.max_level {
            parse_ps(fields.info)
        } else {
            None
        };
        Ok(state.keep(
            fields.pos.saturating_sub(1),
            fields.id,
            false,
            level,
            ps,
            config,
        ))
    })?;

    state.warn_if_late_pops();
    writer.flush()
}

fn run_streaming_bcf<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let mut state = StreamingState::new();
    let mut scratch = Vec::new();

    filter_bcf_to(reader, writer, &mut scratch, |ids, shared| {
        let fields = parse_bcf_filter_fields(
            shared,
            ids,
            config.max_ref_length,
            config.max_allele_length,
            true,
        )?;
        Ok(state.keep(
            fields.pos_0based,
            fields.id,
            fields.popped,
            fields.lv,
            fields.ps,
            config,
        ))
    })?;

    state.warn_if_late_pops();
    writer.flush()
}
