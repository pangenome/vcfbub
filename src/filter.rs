use std::io::{self, Write};
use std::path::Path;

use memchr::{memchr, memchr_iter};
use rustc_hash::FxHashMap;

use crate::gzip::InputReader;
use crate::vcf::{
    AlleleLengths, InfoFields, VcfFields, alt_has_symbolic, compute_allele_lengths, parse_info,
    parse_vcf_fields,
};

const FLAG_KEEP: u8 = 1;
const FLAG_OVERSIZED: u8 = 2;

#[derive(Debug, Clone)]
pub struct FilterConfig {
    pub max_level: i32,
    pub max_ref_length: usize,
    pub max_allele_length: usize,
    pub max_alt_length: usize,
    pub max_indel_length: usize,
    pub keep_childless: bool,
    pub threads: usize,
    pub debug: bool,
    pub command_header: Option<String>,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            max_level: i32::MAX,
            max_ref_length: usize::MAX,
            max_allele_length: usize::MAX,
            max_alt_length: usize::MAX,
            max_indel_length: usize::MAX,
            keep_childless: false,
            threads: 1,
            debug: false,
            command_header: None,
        }
    }
}

impl FilterConfig {
    #[inline]
    pub fn need_alt_lengths(&self) -> bool {
        self.max_allele_length != usize::MAX
            || self.max_alt_length != usize::MAX
            || self.max_indel_length != usize::MAX
    }

    #[inline]
    pub fn is_oversized(&self, lens: &AlleleLengths) -> bool {
        lens.ref_len > self.max_ref_length
            || lens.max_allele_len > self.max_allele_length
            || lens.max_alt_len > self.max_alt_length
            || lens.max_indel_len > self.max_indel_length
    }
}

#[derive(Default)]
struct ChromInterner(FxHashMap<Box<[u8]>, u32>);

impl ChromInterner {
    #[inline]
    fn intern(&mut self, chrom: &[u8]) -> u32 {
        if let Some(&id) = self.0.get(chrom) {
            return id;
        }
        let id = u32::try_from(self.0.len()).expect("too many contigs");
        self.0.insert(Box::from(chrom), id);
        id
    }

    #[inline]
    fn get(&self, chrom: &[u8]) -> Option<u32> {
        self.0.get(chrom).copied()
    }
}

struct ChromMap<T>(Vec<FxHashMap<Box<[u8]>, Vec<T>>>);

impl<T> Default for ChromMap<T> {
    fn default() -> Self {
        Self(Vec::new())
    }
}

impl<T> ChromMap<T> {
    #[inline]
    fn push(&mut self, chrom_id: u32, key: &[u8], val: T) {
        let cid = chrom_id as usize;
        if cid >= self.0.len() {
            self.0.resize_with(cid + 1, FxHashMap::default);
        }
        if let Some(vec) = self.0[cid].get_mut(key) {
            vec.push(val);
        } else {
            self.0[cid].insert(Box::from(key), vec![val]);
        }
    }

    #[inline]
    fn get(&self, chrom_id: u32, key: &[u8]) -> Option<&[T]> {
        self.0.get(chrom_id as usize)?.get(key).map(Vec::as_slice)
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.0.iter().all(FxHashMap::is_empty)
    }
}

#[derive(Debug, Clone, Copy)]
struct PoppedSpan {
    pos: u64,
    end: u64,
    level: i32,
}

impl PoppedSpan {
    #[inline]
    fn new(pos: u64, ref_len: usize, level: i32) -> Self {
        Self {
            pos,
            end: pos.saturating_add(ref_len as u64),
            level,
        }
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
    fn has_matching_parent(&self, chrom_id: u32, ps: &[u8], pos: u64, level: i32) -> bool {
        self.get(chrom_id, ps).is_some_and(|cands| {
            if cands.len() > 1 {
                cands
                    .iter()
                    .any(|c| c.matches_child(pos, level) && c.contains_pos(pos))
                    || cands.iter().any(|c| c.matches_child(pos, level))
            } else {
                cands.iter().any(|c| c.matches_child(pos, level))
            }
        })
    }
}

struct OversizedNode {
    rec_idx: usize,
    chrom_id: u32,
    span: PoppedSpan,
    id: Option<Box<[u8]>>,
    parent_id: Option<Box<[u8]>>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum NodeState {
    Unvisited,
    Visiting,
    Popped,
    KeptChildless,
    Dropped,
}

#[inline]
fn log_popped(id: Option<&[u8]>, pos: u64) {
    eprintln!(
        "popped {} {}",
        String::from_utf8_lossy(id.unwrap_or(b".")),
        pos
    );
}

#[inline]
fn parse_record_meta<'a>(
    line: &'a [u8],
    need_alt: bool,
    svlens: &mut Vec<i64>,
) -> io::Result<(VcfFields<'a>, InfoFields<'a>, AlleleLengths)> {
    let fields = parse_vcf_fields(line)?;
    let has_sym = alt_has_symbolic(fields.alt_field);
    let info = parse_info(fields.info, has_sym, svlens)?;
    let lens = compute_allele_lengths(
        fields.pos,
        fields.ref_allele,
        fields.alt_field,
        svlens,
        info.end,
        need_alt,
    );
    Ok((fields, info, lens))
}

fn resolve_node(
    idx: usize,
    nodes: &[OversizedNode],
    nodes_by_id: &ChromMap<usize>,
    ps_children: &ChromMap<(u64, i32)>,
    states: &mut [NodeState],
    config: &FilterConfig,
) -> NodeState {
    if states[idx] != NodeState::Unvisited {
        return states[idx];
    }
    states[idx] = NodeState::Visiting;

    let node = &nodes[idx];
    let active = if node.span.level <= config.max_level {
        true
    } else if let Some(ps) = node.parent_id.as_deref()
        && let Some(candidates) = nodes_by_id.get(node.chrom_id, ps)
    {
        [true, false].into_iter().any(|exact_match| {
            candidates.iter().any(|&p_idx| {
                let p_span = nodes[p_idx].span;
                let is_exact = p_span.contains_pos(node.span.pos)
                    && p_span.level.checked_add(1) == Some(node.span.level);
                p_idx != idx
                    && states[p_idx] != NodeState::Visiting
                    && p_span.matches_child(node.span.pos, node.span.level)
                    && (candidates.len() <= 1 || is_exact == exact_match)
                    && resolve_node(p_idx, nodes, nodes_by_id, ps_children, states, config)
                        == NodeState::Popped
            })
        })
    } else {
        false
    };

    let state = if !active {
        NodeState::Dropped
    } else if config.keep_childless {
        let has_children = node.id.as_deref().is_some_and(|id| {
            ps_children.get(node.chrom_id, id).is_some_and(|children| {
                children
                    .iter()
                    .any(|&(cpos, clevel)| node.span.matches_child(cpos, clevel))
            })
        });
        if has_children {
            NodeState::Popped
        } else {
            NodeState::KeptChildless
        }
    } else {
        NodeState::Popped
    };

    states[idx] = state;
    state
}

fn handle_owned_line<W: Write>(
    line: &[u8],
    writer: &mut W,
    cmd_hdr: Option<&[u8]>,
    header_done: &mut bool,
    keep: &mut impl FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<()> {
    if !*header_done && line[0] == b'#' {
        if line.starts_with(b"#CHROM") {
            *header_done = true;
            if let Some(hdr) = cmd_hdr {
                writer.write_all(hdr)?;
            }
        }
        writer.write_all(line)
    } else {
        *header_done = true;
        if keep(line)? {
            writer.write_all(line)?;
        }
        Ok(())
    }
}

fn filter_lines_to<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    scratch: &mut Vec<u8>,
    cmd_hdr: Option<&[u8]>,
    mut keep: impl FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<()> {
    scratch.clear();
    let mut header_done = false;

    reader.for_each_chunk(|chunk| {
        let mut start = 0;
        if !scratch.is_empty() {
            if let Some(nl) = memchr(b'\n', chunk) {
                scratch.extend_from_slice(&chunk[..=nl]);
                handle_owned_line(scratch, writer, cmd_hdr, &mut header_done, &mut keep)?;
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
            let k = if !header_done && line[0] == b'#' {
                if line.starts_with(b"#CHROM") {
                    header_done = true;
                    if let Some(hdr) = cmd_hdr {
                        if let Some(rs) = run_start.take() {
                            writer.write_all(&chunk[rs..start])?;
                        }
                        writer.write_all(hdr)?;
                    }
                }
                true
            } else {
                header_done = true;
                keep(line)?
            };
            if k {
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

    if !scratch.is_empty() {
        handle_owned_line(scratch, writer, cmd_hdr, &mut header_done, &mut keep)?;
    }
    scratch.clear();
    Ok(())
}

/// Runs the two-pass snarl-tree filter on a seekable file path.
pub fn run_two_pass<W: Write>(
    input_path: &Path,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    let need_alt = config.need_alt_lengths();
    let threads = config.threads.max(1);
    let mut svlens = Vec::new();
    let mut interner = ChromInterner::default();
    let mut flags = Vec::new();
    let mut oversized_nodes = Vec::new();
    let mut ps_children = ChromMap::<(u64, i32)>::default();
    let mut scratch = Vec::new();

    let mut r1 = InputReader::from_path(input_path, threads)?;
    filter_lines_to(&mut r1, &mut io::sink(), &mut scratch, None, |line| {
        let (fields, info, lens) = parse_record_meta(line, need_alt, &mut svlens)?;
        let chrom_id = interner.intern(fields.chrom);
        if config.keep_childless && let Some(ps) = info.parent_snarl {
            ps_children.push(chrom_id, ps, (fields.pos, info.level));
        }
        let rec_idx = flags.len();
        if config.is_oversized(&lens) {
            flags.push(FLAG_OVERSIZED);
            oversized_nodes.push(OversizedNode {
                rec_idx,
                chrom_id,
                span: PoppedSpan::new(fields.pos, lens.ref_len, info.level),
                id: fields.id.map(Box::from),
                parent_id: info.parent_snarl.map(Box::from),
            });
        } else {
            flags.push(u8::from(info.level <= config.max_level));
        }
        Ok(false)
    })?;

    let mut nodes_by_id = ChromMap::<usize>::default();
    for (node_idx, node) in oversized_nodes.iter().enumerate() {
        if let Some(id) = node.id.as_deref() {
            nodes_by_id.push(node.chrom_id, id, node_idx);
        }
    }

    let mut states = vec![NodeState::Unvisited; oversized_nodes.len()];
    for node_idx in 0..oversized_nodes.len() {
        resolve_node(
            node_idx,
            &oversized_nodes,
            &nodes_by_id,
            &ps_children,
            &mut states,
            config,
        );
    }

    let mut popped_map = ChromMap::<PoppedSpan>::default();
    for (node_idx, node) in oversized_nodes.iter().enumerate() {
        match states[node_idx] {
            NodeState::Popped => {
                if config.debug {
                    log_popped(node.id.as_deref(), node.span.pos);
                }
                if let Some(id) = node.id.as_deref() {
                    popped_map.push(node.chrom_id, id, node.span);
                }
            }
            NodeState::KeptChildless => flags[node.rec_idx] |= FLAG_KEEP,
            _ => {}
        }
    }
    drop((states, nodes_by_id, ps_children, oversized_nodes));

    let cmd_str = config
        .command_header
        .as_ref()
        .map(|c| format!("##vcfbub_command={c}\n"));
    let no_popped = popped_map.is_empty();
    let mut idx2 = 0usize;

    let mut r2 = InputReader::from_path(input_path, threads)?;
    filter_lines_to(
        &mut r2,
        writer,
        &mut scratch,
        cmd_str.as_deref().map(str::as_bytes),
        |line| {
            let f = flags[idx2];
            idx2 += 1;
            if f & FLAG_KEEP != 0 {
                return Ok(true);
            }
            if no_popped || (f & FLAG_OVERSIZED != 0) {
                return Ok(false);
            }
            let fields = parse_vcf_fields(line)?;
            let info = parse_info(fields.info, false, &mut svlens)?;
            Ok(info.parent_snarl.is_some_and(|ps| {
                interner
                    .get(fields.chrom)
                    .is_some_and(|cid| popped_map.has_matching_parent(cid, ps, fields.pos, info.level))
            }))
        },
    )?;

    writer.flush()
}

/// Runs single-pass streaming filtering over `reader` (parent snarls must precede children).
pub fn run_streaming<W: Write>(
    reader: &mut InputReader<'_>,
    writer: &mut W,
    config: &FilterConfig,
) -> io::Result<()> {
    if config.keep_childless {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--keep-childless requires two-pass file input and cannot be used with --streaming or stdin",
        ));
    }

    let need_alt = config.need_alt_lengths();
    let mut svlens = Vec::new();
    let mut interner = ChromInterner::default();
    let mut popped_map = ChromMap::<PoppedSpan>::default();
    let mut scratch = Vec::new();
    let cmd_str = config
        .command_header
        .as_ref()
        .map(|c| format!("##vcfbub_command={c}\n"));

    filter_lines_to(
        reader,
        writer,
        &mut scratch,
        cmd_str.as_deref().map(str::as_bytes),
        |line| {
            let (fields, info, lens) = parse_record_meta(line, need_alt, &mut svlens)?;
            let chrom_id = interner.intern(fields.chrom);
            let active = info.level <= config.max_level
                || info.parent_snarl.is_some_and(|ps| {
                    popped_map.has_matching_parent(chrom_id, ps, fields.pos, info.level)
                });
            if !active {
                return Ok(false);
            }
            if config.is_oversized(&lens) {
                if config.debug {
                    log_popped(fields.id, fields.pos);
                }
                if let Some(id) = fields.id {
                    popped_map.push(
                        chrom_id,
                        id,
                        PoppedSpan::new(fields.pos, lens.ref_len, info.level),
                    );
                }
                Ok(false)
            } else {
                Ok(true)
            }
        },
    )?;

    writer.flush()
}
