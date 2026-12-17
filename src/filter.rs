use std::io::{self, Write};
use std::path::Path;

use memchr::{memchr, memchr_iter};
use rustc_hash::FxHashSet;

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

fn filter_lines_to<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    scratch: &mut Vec<u8>,
    mut keep: impl FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<()> {
    scratch.clear();
    reader.for_each_chunk(|chunk| {
        let mut start = 0;
        if !scratch.is_empty() {
            if let Some(nl) = memchr(b'\n', chunk) {
                scratch.extend_from_slice(&chunk[..=nl]);
                if keep(scratch)? {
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
            if keep(&chunk[start..=abs_nl])? {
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
    if !scratch.is_empty() && keep(scratch)? {
        writer.write_all(scratch)?;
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
            popped_bubbles.insert(Box::from(fields.id));
            return Ok(false);
        }

        let level = parse_lv(fields.info)?;
        if level <= config.max_level {
            return Ok(true);
        }
        Ok(parse_ps(fields.info).is_some_and(|ps| popped_bubbles.contains(ps)))
    })?;

    writer.flush()
}
