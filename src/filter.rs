use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use memchr::{memchr, memchr_iter};
use rustc_hash::FxHashMap;

use crate::gzip::InputReader;
use crate::vcf::{
    AlleleLengths, InfoFields, InfoSchema, VcfFields, parse_header_info, parse_info_ext,
    parse_vcf_fields, alt_has_symbolic, compute_allele_lengths_filtered, rewrite_record_line,
};

const FLAG_KEEP: u8 = 1;
const FLAG_OVERSIZED: u8 = 2;
const FLAG_REWRITE_TRIM: u8 = 4;
const FLAG_DROP: u8 = 8;
const POP_REASONS: [(u8, &str); 6] = [
    (1, "ref"), (2, "allele"), (4, "alt"), (8, "indel"), (16, "max_alleles"), (32, "total_alt_len"),
];

#[derive(Debug, Clone, Default)]
pub struct RunStats {
    pub mode: &'static str,
    pub threads: usize,
    pub wall_ns: u64,
    pub in_rec: u64,
    pub out_rec: u64,
    pub popped: u64,
    pub kept_childless: u64,
    pub promoted: u64,
    pub ac0_drop: u64,
    pub ac0_trim_sites: u64,
    pub ac0_trim_alleles: u64,
    pub stripped_bytes: u64,
}

impl RunStats {
    pub fn print_stderr(&self) {
        let wall_ms = self.wall_ns as f64 / 1e6;
        let mut err = io::stderr().lock();
        let _ = writeln!(
            err,
            "[vcfbub::stats] mode={} threads={} wall_ms={wall_ms:.1} in_rec={} out_rec={} popped={} promoted={} childless={} ac0_drop={} ac0_trim={}/{} stripped_B={}",
            self.mode, self.threads, self.in_rec, self.out_rec, self.popped, self.promoted,
            self.kept_childless, self.ac0_drop, self.ac0_trim_sites, self.ac0_trim_alleles, self.stripped_bytes,
        );
        let _ = writeln!(
            err,
            "[vcfbub::stats::json] {{\"mode\":\"{}\",\"threads\":{},\"wall_ms\":{wall_ms:.3},\"in_rec\":{},\"out_rec\":{},\"popped\":{},\"kept_childless\":{},\"promoted\":{},\"ac0_drop\":{},\"ac0_trim_sites\":{},\"ac0_trim_alleles\":{},\"stripped_bytes\":{}}}",
            self.mode, self.threads, self.in_rec, self.out_rec, self.popped, self.kept_childless,
            self.promoted, self.ac0_drop, self.ac0_trim_sites, self.ac0_trim_alleles, self.stripped_bytes,
        );
    }
}

#[derive(Debug, Clone)]
pub struct FilterConfig {
    pub max_level: i32,
    pub max_ref_length: usize,
    pub max_allele_length: usize,
    pub max_alt_length: usize,
    pub max_indel_length: usize,
    pub max_alleles: usize,
    pub max_total_alt_length: usize,
    pub keep_childless: bool,
    pub filter_ac0: bool,
    pub trim_unused_alleles: bool,
    pub strip_info: Vec<Box<[u8]>>,
    pub popped_bed: Option<PathBuf>,
    pub threads: usize,
    pub debug: bool,
    pub command_header: Option<String>,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            max_level: i32::MAX, max_ref_length: usize::MAX, max_allele_length: usize::MAX,
            max_alt_length: usize::MAX, max_indel_length: usize::MAX, max_alleles: usize::MAX,
            max_total_alt_length: usize::MAX, keep_childless: false, filter_ac0: false,
            trim_unused_alleles: false, strip_info: Vec::new(), popped_bed: None,
            threads: 1, debug: false, command_header: None,
        }
    }
}

impl FilterConfig {
    #[inline]
    pub fn need_alt_lengths(&self) -> bool {
        self.max_allele_length != usize::MAX
            || self.max_alt_length != usize::MAX
            || self.max_indel_length != usize::MAX
            || self.max_alleles != usize::MAX
            || self.max_total_alt_length != usize::MAX
    }

    #[inline]
    pub fn eval_pop_reasons(&self, lens: &AlleleLengths) -> u8 {
        let mut r = 0u8;
        if lens.ref_len > self.max_ref_length { r |= 1; }
        if lens.max_allele_len > self.max_allele_length { r |= 2; }
        if lens.max_alt_len > self.max_alt_length { r |= 4; }
        if lens.max_indel_len > self.max_indel_length { r |= 8; }
        if lens.num_alts > self.max_alleles { r |= 16; }
        if lens.total_alt_len > self.max_total_alt_length { r |= 32; }
        r
    }
}

#[derive(Default)]
struct ChromInterner {
    map: FxHashMap<Box<[u8]>, u32>,
    names: Vec<Box<[u8]>>,
}

impl ChromInterner {
    #[inline]
    fn intern(&mut self, chrom: &[u8]) -> u32 {
        if let Some(&id) = self.map.get(chrom) { return id; }
        let id = u32::try_from(self.names.len()).expect("too many contigs");
        let boxed: Box<[u8]> = Box::from(chrom);
        self.names.push(boxed.clone());
        self.map.insert(boxed, id);
        id
    }
}

struct ChromMap<T>(Vec<FxHashMap<Box<[u8]>, Vec<T>>>);

impl<T> Default for ChromMap<T> {
    fn default() -> Self { Self(Vec::new()) }
}

impl<T> ChromMap<T> {
    #[inline]
    fn push(&mut self, chrom_id: u32, key: &[u8], val: T) {
        let cid = chrom_id as usize;
        if cid >= self.0.len() { self.0.resize_with(cid + 1, FxHashMap::default); }
        if let Some(v) = self.0[cid].get_mut(key) {
            v.push(val);
        } else {
            self.0[cid].insert(Box::from(key), vec![val]);
        }
    }

    #[inline]
    fn get(&self, chrom_id: u32, key: &[u8]) -> Option<&[T]> {
        self.0.get(chrom_id as usize)?.get(key).map(Vec::as_slice)
    }
}

#[derive(Debug, Clone, Copy)]
struct PoppedSpan { pos: u64, end: u64, level: i32, bed_idx: Option<usize> }

impl PoppedSpan {
    #[inline]
    fn new(pos: u64, ref_len: usize, level: i32) -> Self {
        Self { pos, end: pos.saturating_add(ref_len as u64), level, bed_idx: None }
    }
    #[inline]
    fn matches_child(&self, child_pos: u64, child_level: i32) -> bool {
        self.level < child_level && child_pos >= self.pos.saturating_sub(1)
    }
    #[inline]
    fn contains_pos(&self, child_pos: u64) -> bool {
        child_pos >= self.pos.saturating_sub(1) && child_pos <= self.end
    }
}

impl ChromMap<PoppedSpan> {
    #[inline]
    fn matching_parent(&self, chrom_id: u32, ps: &[u8], pos: u64, level: i32) -> Option<PoppedSpan> {
        let cands = self.get(chrom_id, ps)?;
        if cands.len() > 1
            && let Some(&exact) = cands.iter().find(|c| c.matches_child(pos, level) && c.contains_pos(pos))
        {
            return Some(exact);
        }
        cands.iter().copied().find(|c| c.matches_child(pos, level))
    }
}

struct BedRecord {
    chrom_id: u32,
    start0: u64,
    end: u64,
    id: Option<Box<[u8]>>,
    level: i32,
    reasons: u8,
    promoted_children: u64,
}

fn format_reasons(r: u8) -> String {
    let mut s = String::new();
    for &(bit, name) in &POP_REASONS {
        if r & bit != 0 {
            if !s.is_empty() { s.push(','); }
            s.push_str(name);
        }
    }
    if s.is_empty() { String::from(".") } else { s }
}

#[derive(Default)]
struct WorkBufs { svlens: Vec<i64>, ac_buf: Vec<u32>, keep_mask: Vec<bool>, old_to_new: Vec<Option<u32>> }

struct PopState {
    interner: ChromInterner,
    popped_map: ChromMap<PoppedSpan>,
    bed_records: Vec<BedRecord>,
    stats: RunStats,
}

impl PopState {
    fn new(mode: &'static str, threads: usize) -> Self {
        Self {
            interner: ChromInterner::default(),
            popped_map: ChromMap::default(),
            bed_records: Vec::new(),
            stats: RunStats { mode, threads: threads.max(1), ..Default::default() },
        }
    }

    #[inline]
    fn record_popped(&mut self, chrom_id: u32, id: Option<&[u8]>, span: PoppedSpan, reasons: u8, cfg: &FilterConfig) {
        self.stats.popped += 1;
        if cfg.debug {
            eprintln!("popped {} {}", String::from_utf8_lossy(id.unwrap_or(b".")), span.pos);
        }
        let bed_idx = cfg.popped_bed.is_some().then(|| {
            let bi = self.bed_records.len();
            self.bed_records.push(BedRecord {
                chrom_id, start0: span.pos.saturating_sub(1), end: span.end.saturating_sub(1),
                id: id.map(Box::from), level: span.level, reasons, promoted_children: 0,
            });
            bi
        });
        if let Some(id_bytes) = id {
            self.popped_map.push(chrom_id, id_bytes, PoppedSpan { bed_idx, ..span });
        }
    }

    #[inline]
    fn record_promoted(&mut self, bed_idx: Option<usize>) {
        self.stats.promoted += 1;
        if let Some(bi) = bed_idx {
            self.bed_records[bi].promoted_children += 1;
        }
    }

    #[inline]
    fn emit_kept(
        &mut self,
        line: &[u8],
        (needs_trim, has_strip): (bool, bool),
        cfg: &FilterConfig,
        schema: &InfoSchema,
        rewrite_buf: &mut Vec<u8>,
        bufs: &mut WorkBufs,
    ) -> io::Result<EmitAction> {
        if !needs_trim && !has_strip {
            return Ok(EmitAction::KeepRaw);
        }
        if needs_trim { self.stats.ac0_trim_sites += 1; }
        let (sb, ta) = rewrite_record_line(
            line, &cfg.strip_info, needs_trim.then_some(bufs.keep_mask.as_slice()),
            schema, rewrite_buf, &mut bufs.old_to_new,
        )?;
        self.stats.stripped_bytes += sb;
        self.stats.ac0_trim_alleles += ta;
        Ok(EmitAction::KeepRewritten)
    }

    fn finish<W: Write>(mut self, writer: &mut W, out_rec: u64, hdr_stripped: u64, cfg: &FilterConfig, t0: Instant) -> io::Result<RunStats> {
        writer.flush()?;
        self.stats.out_rec = out_rec;
        self.stats.stripped_bytes += hdr_stripped;
        if let Some(bed_path) = cfg.popped_bed.as_deref() {
            let mut w = BufWriter::new(File::create(bed_path)?);
            writeln!(w, "#chrom\tstart\tend\tid\tlevel\treason\tpromoted_children")?;
            for r in &self.bed_records {
                writeln!(
                    w, "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    String::from_utf8_lossy(&self.interner.names[r.chrom_id as usize]),
                    r.start0, r.end, String::from_utf8_lossy(r.id.as_deref().unwrap_or(b".")),
                    r.level, format_reasons(r.reasons), r.promoted_children,
                )?;
            }
            w.flush()?;
        }
        self.stats.wall_ns = t0.elapsed().as_nanos() as u64;
        Ok(self.stats)
    }
}

struct OversizedNode {
    rec_idx: usize,
    chrom_id: u32,
    span: PoppedSpan,
    id: Option<Box<[u8]>>,
    parent_id: Option<Box<[u8]>>,
    reasons: u8,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ActiveState { Unvisited, Visiting, Active, Inactive }

#[inline]
fn parse_record_meta<'a>(
    line: &'a [u8],
    config: &FilterConfig,
    need_alt: bool,
    strip_info: &[Box<[u8]>],
    bufs: &mut WorkBufs,
) -> io::Result<(VcfFields<'a>, InfoFields<'a>, AlleleLengths, bool, bool)> {
    let fields = parse_vcf_fields(line)?;
    let need_ac = config.filter_ac0 || config.trim_unused_alleles;
    let info = parse_info_ext(fields.info, alt_has_symbolic(fields.alt_field), need_ac, strip_info, &mut bufs.svlens, &mut bufs.ac_buf)?;
    bufs.keep_mask.clear();
    let (ac_keep, needs_trim) = if need_ac && info.has_ac && !bufs.ac_buf.is_empty() {
        if !bufs.ac_buf.iter().any(|&c| c > 0) {
            (false, false)
        } else if config.trim_unused_alleles && bufs.ac_buf.contains(&0) {
            bufs.keep_mask.extend(bufs.ac_buf.iter().map(|&c| c > 0));
            (true, true)
        } else {
            (true, false)
        }
    } else {
        (true, false)
    };
    let lens = if ac_keep {
        compute_allele_lengths_filtered(
            fields.pos, fields.ref_allele, fields.alt_field, &bufs.svlens, info.end,
            need_alt, needs_trim.then_some(bufs.keep_mask.as_slice()),
        )
    } else {
        AlleleLengths::default()
    };
    Ok((fields, info, lens, ac_keep, needs_trim))
}

fn resolve_active(idx: usize, nodes: &[OversizedNode], nodes_by_id: &ChromMap<usize>, states: &mut [ActiveState], max_level: i32) -> ActiveState {
    if states[idx] != ActiveState::Unvisited { return states[idx]; }
    states[idx] = ActiveState::Visiting;
    let node = &nodes[idx];
    let active = if node.span.level <= max_level {
        true
    } else if let Some(ps) = node.parent_id.as_deref()
        && let Some(cands) = nodes_by_id.get(node.chrom_id, ps)
    {
        [true, false].into_iter().any(|exact_match| {
            cands.iter().any(|&p_idx| {
                let p_span = nodes[p_idx].span;
                let is_exact = p_span.contains_pos(node.span.pos) && p_span.level.checked_add(1) == Some(node.span.level);
                p_idx != idx
                    && states[p_idx] != ActiveState::Visiting
                    && p_span.matches_child(node.span.pos, node.span.level)
                    && (cands.len() <= 1 || is_exact == exact_match)
                    && resolve_active(p_idx, nodes, nodes_by_id, states, max_level) == ActiveState::Active
            })
        })
    } else {
        false
    };
    states[idx] = if active { ActiveState::Active } else { ActiveState::Inactive };
    states[idx]
}

enum EmitAction { Drop, KeepRaw, KeepRewritten }
enum HeaderAction { Keep, Drop, InjectCmd }

struct LineState<'a, W: Write> {
    writer: &'a mut W,
    cmd_hdr: Option<&'a [u8]>,
    strip_info: &'a [Box<[u8]>],
    schema: InfoSchema,
    header_done: bool,
    rewrite_buf: Vec<u8>,
    out_rec: u64,
    stripped: u64,
}

impl<'a, W: Write> LineState<'a, W> {
    #[inline]
    fn classify_header(&mut self, line: &[u8]) -> HeaderAction {
        if !self.strip_info.is_empty()
            && parse_header_info(line).is_some_and(|(id, _)| self.strip_info.iter().any(|s| s.as_ref() == id))
        {
            self.stripped += line.len() as u64;
            return HeaderAction::Drop;
        }
        self.schema.observe_header_line(line);
        if line.starts_with(b"#CHROM") {
            self.header_done = true;
            if self.cmd_hdr.is_some() { return HeaderAction::InjectCmd; }
        }
        HeaderAction::Keep
    }

    #[inline]
    fn flush_run(&mut self, buf: &[u8], run_start: &mut Option<usize>, end: usize) -> io::Result<()> {
        if let Some(rs) = run_start.take() { self.writer.write_all(&buf[rs..end])?; }
        Ok(())
    }

    #[inline]
    fn emit_single(
        &mut self,
        line: &[u8],
        keep: &mut impl FnMut(&[u8], &mut Vec<u8>, &InfoSchema) -> io::Result<EmitAction>,
    ) -> io::Result<()> {
        if !self.header_done && line[0] == b'#' {
            match self.classify_header(line) {
                HeaderAction::Drop => return Ok(()),
                HeaderAction::InjectCmd => {
                    if let Some(hdr) = self.cmd_hdr { self.writer.write_all(hdr)?; }
                }
                HeaderAction::Keep => {}
            }
            return self.writer.write_all(line);
        }
        self.header_done = true;
        match keep(line, &mut self.rewrite_buf, &self.schema)? {
            EmitAction::Drop => Ok(()),
            EmitAction::KeepRaw => { self.out_rec += 1; self.writer.write_all(line) }
            EmitAction::KeepRewritten => { self.out_rec += 1; self.writer.write_all(&self.rewrite_buf) }
        }
    }
}

fn filter_lines_to<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    scratch: &mut Vec<u8>,
    cmd_hdr: Option<&[u8]>,
    strip_info: &[Box<[u8]>],
    mut keep: impl FnMut(&[u8], &mut Vec<u8>, &InfoSchema) -> io::Result<EmitAction>,
) -> io::Result<(u64, u64)> {
    scratch.clear();
    let mut st = LineState {
        writer, cmd_hdr, strip_info, schema: InfoSchema::default(),
        header_done: false, rewrite_buf: Vec::new(), out_rec: 0, stripped: 0,
    };

    reader.for_each_chunk(|chunk| {
        let mut start = 0;
        if !scratch.is_empty() {
            if let Some(nl) = memchr(b'\n', chunk) {
                scratch.extend_from_slice(&chunk[..=nl]);
                st.emit_single(scratch, &mut keep)?;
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
            if !st.header_done && line[0] == b'#' {
                match st.classify_header(line) {
                    HeaderAction::Drop => st.flush_run(chunk, &mut run_start, start)?,
                    HeaderAction::InjectCmd => {
                        st.flush_run(chunk, &mut run_start, start)?;
                        if let Some(hdr) = st.cmd_hdr { st.writer.write_all(hdr)?; }
                        run_start.get_or_insert(start);
                    }
                    HeaderAction::Keep => { run_start.get_or_insert(start); }
                }
            } else {
                st.header_done = true;
                match keep(line, &mut st.rewrite_buf, &st.schema)? {
                    EmitAction::Drop => st.flush_run(chunk, &mut run_start, start)?,
                    EmitAction::KeepRaw => { st.out_rec += 1; run_start.get_or_insert(start); }
                    EmitAction::KeepRewritten => {
                        st.flush_run(chunk, &mut run_start, start)?;
                        st.writer.write_all(&st.rewrite_buf)?;
                        st.out_rec += 1;
                    }
                }
            }
            start = abs_nl + 1;
        }
        st.flush_run(chunk, &mut run_start, start)?;
        if start < chunk.len() { scratch.extend_from_slice(&chunk[start..]); }
        Ok(())
    })?;

    if !scratch.is_empty() { st.emit_single(scratch, &mut keep)?; }
    scratch.clear();
    Ok((st.out_rec, st.stripped))
}

/// Runs the two-pass snarl-tree filter to `writer`, returning run statistics.
pub fn run_two_pass<W: Write>(input_path: &Path, writer: &mut W, config: &FilterConfig) -> io::Result<RunStats> {
    let t_total = Instant::now();
    let threads = config.threads.max(1);
    let need_alt = config.need_alt_lengths();
    let (mut bufs, mut pop) = (WorkBufs::default(), PopState::new("two-pass", threads));
    let (mut flags, mut oversized_nodes, mut scratch) = (Vec::new(), Vec::new(), Vec::new());
    let mut surviving_children = ChromMap::<(u64, i32)>::default();

    let mut r1 = InputReader::from_path(input_path, threads)?;
    filter_lines_to(&mut r1, &mut io::sink(), &mut scratch, None, &[], |line, _, _| {
        pop.stats.in_rec += 1;
        let (fields, info, lens, ac_keep, needs_trim) =
            parse_record_meta(line, config, need_alt, &[], &mut bufs)?;
        if !ac_keep {
            pop.stats.ac0_drop += 1;
            flags.push(FLAG_DROP);
            return Ok(EmitAction::Drop);
        }
        let chrom_id = pop.interner.intern(fields.chrom);
        if config.keep_childless && let Some(ps) = info.parent_snarl {
            surviving_children.push(chrom_id, ps, (fields.pos, info.level));
        }
        let reasons = config.eval_pop_reasons(&lens);
        let trim_bit = if needs_trim { FLAG_REWRITE_TRIM } else { 0 };
        if reasons != 0 {
            flags.push(FLAG_OVERSIZED | trim_bit);
            oversized_nodes.push(OversizedNode {
                rec_idx: flags.len() - 1, chrom_id,
                span: PoppedSpan::new(fields.pos, lens.ref_len, info.level),
                id: fields.id.map(Box::from), parent_id: info.parent_snarl.map(Box::from), reasons,
            });
        } else {
            flags.push(u8::from(info.level <= config.max_level) | trim_bit);
        }
        Ok(EmitAction::Drop)
    })?;

    let mut nodes_by_id = ChromMap::<usize>::default();
    for (node_idx, node) in oversized_nodes.iter().enumerate() {
        if let Some(id) = node.id.as_deref() { nodes_by_id.push(node.chrom_id, id, node_idx); }
    }
    let mut active_states = vec![ActiveState::Unvisited; oversized_nodes.len()];
    for node_idx in 0..oversized_nodes.len() {
        resolve_active(node_idx, &oversized_nodes, &nodes_by_id, &mut active_states, config.max_level);
    }

    let mut has_popped = false;
    for (node_idx, node) in oversized_nodes.iter().enumerate() {
        if active_states[node_idx] != ActiveState::Active { continue; }
        let has_child = config.keep_childless
            && node.id.as_deref().is_some_and(|id| {
                surviving_children.get(node.chrom_id, id)
                    .is_some_and(|cs| cs.iter().any(|&(cpos, clevel)| node.span.matches_child(cpos, clevel)))
            });
        if config.keep_childless && !has_child {
            pop.stats.kept_childless += 1;
            flags[node.rec_idx] |= FLAG_KEEP;
        } else {
            has_popped = true;
            pop.record_popped(node.chrom_id, node.id.as_deref(), node.span, node.reasons, config);
        }
    }
    drop((active_states, nodes_by_id, surviving_children, oversized_nodes));

    let cmd_str = config.command_header.as_ref().map(|c| format!("##vcfbub_command={c}\n"));
    let mut idx2 = 0usize;
    let mut r2 = InputReader::from_path(input_path, threads)?;
    let (out_rec, hdr_stripped) = filter_lines_to(
        &mut r2, writer, &mut scratch, cmd_str.as_deref().map(str::as_bytes), &config.strip_info,
        |line, rewrite_buf, schema| {
            let f = flags[idx2];
            idx2 += 1;
            let needs_trim = f & FLAG_REWRITE_TRIM != 0;
            let parse_p2 = |bufs: &mut WorkBufs| -> io::Result<(VcfFields<'_>, InfoFields<'_>)> {
                let fields = parse_vcf_fields(line)?;
                let info = parse_info_ext(fields.info, false, needs_trim, &config.strip_info, &mut bufs.svlens, &mut bufs.ac_buf)?;
                Ok((fields, info))
            };
            let has_strip = if f & FLAG_KEEP != 0 {
                if needs_trim || !config.strip_info.is_empty() { parse_p2(&mut bufs)?.1.has_strip } else { false }
            } else if !has_popped || (f & (FLAG_OVERSIZED | FLAG_DROP) != 0) {
                return Ok(EmitAction::Drop);
            } else {
                let (fields, info) = parse_p2(&mut bufs)?;
                let promoted = info.parent_snarl.and_then(|ps| {
                    pop.interner.map.get(fields.chrom).copied()
                        .and_then(|cid| pop.popped_map.matching_parent(cid, ps, fields.pos, info.level))
                });
                let Some(parent) = promoted else { return Ok(EmitAction::Drop); };
                pop.record_promoted(parent.bed_idx);
                info.has_strip
            };
            if needs_trim {
                bufs.keep_mask.clear();
                bufs.keep_mask.extend(bufs.ac_buf.iter().map(|&c| c > 0));
            }
            pop.emit_kept(line, (needs_trim, has_strip), config, schema, rewrite_buf, &mut bufs)
        },
    )?;
    pop.finish(writer, out_rec, hdr_stripped, config, t_total)
}

/// Runs single-pass streaming filtering to `writer`, returning run statistics.
pub fn run_streaming<W: Write>(reader: &mut InputReader<'_>, writer: &mut W, config: &FilterConfig) -> io::Result<RunStats> {
    if config.keep_childless {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--keep-childless requires two-pass file input and cannot be used with --streaming or stdin",
        ));
    }
    let t_total = Instant::now();
    let need_alt = config.need_alt_lengths();
    let (mut bufs, mut pop, mut scratch) = (WorkBufs::default(), PopState::new("streaming", config.threads), Vec::new());
    let cmd_str = config.command_header.as_ref().map(|c| format!("##vcfbub_command={c}\n"));

    let (out_rec, hdr_stripped) = filter_lines_to(
        reader, writer, &mut scratch, cmd_str.as_deref().map(str::as_bytes), &config.strip_info,
        |line, rewrite_buf, schema| {
            pop.stats.in_rec += 1;
            let (fields, info, lens, ac_keep, needs_trim) =
                parse_record_meta(line, config, need_alt, &config.strip_info, &mut bufs)?;
            if !ac_keep {
                pop.stats.ac0_drop += 1;
                return Ok(EmitAction::Drop);
            }
            let chrom_id = pop.interner.intern(fields.chrom);
            let (active, promoted_bi) = if info.level <= config.max_level {
                (true, None)
            } else if let Some(ps) = info.parent_snarl
                && let Some(parent) = pop.popped_map.matching_parent(chrom_id, ps, fields.pos, info.level)
            {
                (true, Some(parent.bed_idx))
            } else {
                (false, None)
            };
            if !active { return Ok(EmitAction::Drop); }

            let reasons = config.eval_pop_reasons(&lens);
            if reasons != 0 {
                pop.record_popped(
                    chrom_id, fields.id, PoppedSpan::new(fields.pos, lens.ref_len, info.level), reasons, config,
                );
                return Ok(EmitAction::Drop);
            }
            if let Some(bed_idx) = promoted_bi { pop.record_promoted(bed_idx); }
            pop.emit_kept(line, (needs_trim, info.has_strip), config, schema, rewrite_buf, &mut bufs)
        },
    )?;
    pop.finish(writer, out_rec, hdr_stripped, config, t_total)
}
