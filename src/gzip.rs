use std::collections::{BTreeMap, VecDeque};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::sync::mpsc::sync_channel;
use std::sync::{Condvar, Mutex};

use sirocco::Format;
use sirocco::inflate::Decoder;

/// 256 KiB buffer matches sirocco's optimal streaming decode buffer size.
const BUF_LEN: usize = 256 * 1024;
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
const BGZF_BATCH_BLOCKS: usize = 16;
/// The BGZF specification limits a block's uncompressed data to 64 KiB.
const BGZF_MAX_BLOCK: usize = 65536;

/// Parses the compressed block length (`BSIZE + 1`) from a BGZF member header.
#[inline]
pub fn parse_bgzf_block_size(header: &[u8]) -> Option<usize> {
    if header.len() < 12 || header[0..4] != [0x1f, 0x8b, 0x08, 0x04] {
        return None;
    }
    let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;
    let extra_end = 12 + xlen;
    if header.len() < extra_end {
        return None;
    }
    let mut pos = 12;
    while pos + 4 <= extra_end {
        let si1 = header[pos];
        let si2 = header[pos + 1];
        let slen = u16::from_le_bytes([header[pos + 2], header[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > extra_end {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([header[pos], header[pos + 1]]) as usize;
            let block_size = bsize + 1;
            return (block_size >= extra_end + 8).then_some(block_size);
        }
        pos += slen;
    }
    None
}

/// Streaming decompressor over a [`BufRead`] supporting concatenated (multi-member)
/// non-BGZF gzip streams.
pub struct MultiGzipReader<R> {
    inner: R,
    decoder: Box<Decoder>,
    buf: Vec<u8>,
    pos: usize,
    full: bool,
    member_done: bool,
}

impl<R: BufRead> MultiGzipReader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            decoder: Box::new(Decoder::new(Format::Gzip)),
            buf: Vec::new(),
            pos: 0,
            full: false,
            member_done: false,
        }
    }

    fn next_chunk_range(&mut self) -> io::Result<Option<(usize, usize)>> {
        if self.buf.is_empty() {
            self.buf = vec![0; BUF_LEN];
        }
        loop {
            let input = self.inner.fill_buf()?;
            let input_empty = input.is_empty();
            if input_empty && self.member_done {
                return Ok(None);
            }
            if self.member_done {
                self.pos = 0;
                self.member_done = false;
                self.full = false;
            } else if self.full {
                self.pos -= self.decoder.make_room(&mut self.buf);
                self.full = false;
            }

            let p = self.decoder.decompress(input, &mut self.buf, input_empty)?;
            let (consumed, out_len, done, full) = (p.consumed, p.output.len(), p.done, p.full);
            self.inner.consume(consumed);
            let start = self.pos;
            self.pos += out_len;
            self.member_done = done;
            self.full = full;
            if out_len > 0 {
                return Ok(Some((start, start + out_len)));
            }
        }
    }

    fn read_prefix(&mut self, dst: &mut Vec<u8>, min_len: usize) -> io::Result<()> {
        while dst.len() < min_len {
            let Some((start, end)) = self.next_chunk_range()? else {
                break;
            };
            dst.extend_from_slice(&self.buf[start..end]);
        }
        Ok(())
    }

    fn for_each_chunk(&mut self, mut on_chunk: impl FnMut(&[u8]) -> io::Result<()>) -> io::Result<()> {
        while let Some((start, end)) = self.next_chunk_range()? {
            on_chunk(&self.buf[start..end])?;
        }
        Ok(())
    }
}

#[inline]
fn for_each_buf_chunk<R: BufRead>(
    reader: &mut R,
    mut on_chunk: impl FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    loop {
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            return Ok(());
        }
        on_chunk(avail)?;
        let n = avail.len();
        reader.consume(n);
    }
}

fn read_bgzf_block<R: BufRead>(r: &mut R, out: &mut Vec<u8>) -> io::Result<Option<usize>> {
    if r.fill_buf()?.is_empty() {
        return Ok(None);
    }
    let start = out.len();
    out.resize(start + 12, 0);
    r.read_exact(&mut out[start..start + 12])?;

    let xlen = u16::from_le_bytes([out[start + 10], out[start + 11]]) as usize;
    out.resize(start + 12 + xlen, 0);
    r.read_exact(&mut out[start + 12..start + 12 + xlen])?;

    let block_size = parse_bgzf_block_size(&out[start..start + 12 + xlen]).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF block header")
    })?;
    out.resize(start + block_size, 0);
    r.read_exact(&mut out[start + 12 + xlen..start + block_size])?;

    let isize = u32::from_le_bytes(
        out[start + block_size - 4..start + block_size]
            .try_into()
            .unwrap(),
    ) as usize;
    if isize > BGZF_MAX_BLOCK {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF block decompresses to more than 65536 bytes",
        ));
    }
    Ok(Some(isize))
}

#[inline]
fn decode_bgzf_block_oneshot(
    decoder: &mut Decoder,
    blk: &[u8],
    dst: &mut [u8],
    isize: usize,
) -> io::Result<()> {
    let mut dummy = [0u8; 1];
    let out = if isize == 0 {
        &mut dummy[..]
    } else {
        &mut dst[..isize]
    };
    let p = decoder.decompress(blk, out, true)?;
    if !p.done || p.output.len() != isize {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF block size mismatch",
        ));
    }
    Ok(())
}

fn for_each_bgzf_chunk_seq<R: BufRead>(
    reader: &mut R,
    mut on_chunk: impl FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    let mut decoder = Box::new(Decoder::new(Format::Gzip));
    let mut blk = Vec::with_capacity(64 * 1024);
    let mut out = vec![0u8; 65536];

    loop {
        blk.clear();
        let Some(isize) = read_bgzf_block(reader, &mut blk)? else {
            return Ok(());
        };
        if out.len() < isize {
            out.resize(isize, 0);
        }
        decode_bgzf_block_oneshot(&mut decoder, &blk, &mut out, isize)?;
        if isize > 0 {
            on_chunk(&out[..isize])?;
        }
    }
}

struct CompressedBatch {
    data: Vec<u8>,
    blocks: Vec<(usize, usize)>,
}

impl CompressedBatch {
    fn with_capacity() -> Self {
        Self {
            data: Vec::with_capacity(BGZF_BATCH_BLOCKS * 32 * 1024),
            blocks: Vec::with_capacity(BGZF_BATCH_BLOCKS),
        }
    }
}

struct WorkQueue {
    queue: VecDeque<(usize, CompressedBatch)>,
    in_pool: Vec<CompressedBatch>,
    out_pool: Vec<Vec<u8>>,
    in_flight: usize,
    closed: bool,
}

struct WorkPool {
    state: Mutex<WorkQueue>,
    cv_not_empty: Condvar,
    cv_not_full: Condvar,
    max_in_flight: usize,
}

impl WorkPool {
    fn close(&self) {
        let mut st = self.state.lock().unwrap();
        self.close_locked(&mut st);
    }

    fn close_locked(&self, st: &mut WorkQueue) {
        st.closed = true;
        self.cv_not_empty.notify_all();
        self.cv_not_full.notify_all();
    }
}

fn for_each_bgzf_chunk_parallel<R: BufRead + Send>(
    reader: &mut R,
    threads: usize,
    mut on_chunk: impl FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    let max_in_flight = threads * 3;
    let pool = WorkPool {
        state: Mutex::new(WorkQueue {
            queue: VecDeque::with_capacity(max_in_flight),
            in_pool: Vec::with_capacity(max_in_flight + 2),
            out_pool: Vec::with_capacity(max_in_flight + 2),
            in_flight: 0,
            closed: false,
        }),
        cv_not_empty: Condvar::new(),
        cv_not_full: Condvar::new(),
        max_in_flight,
    };
    let (tx_out, rx_out) =
        sync_channel::<(usize, io::Result<(Vec<u8>, usize)>)>(max_in_flight);
    let tx_err = tx_out.clone();
    let pool_ref = &pool;

    std::thread::scope(|scope| {
        scope.spawn(move || {
            let mut batch_idx = 0usize;
            loop {
                let mut batch = {
                    let mut st = pool_ref.state.lock().unwrap();
                    while st.in_flight >= pool_ref.max_in_flight && !st.closed {
                        st = pool_ref.cv_not_full.wait(st).unwrap();
                    }
                    if st.closed {
                        break;
                    }
                    st.in_pool.pop().unwrap_or_else(CompressedBatch::with_capacity)
                };
                batch.data.clear();
                batch.blocks.clear();

                let (mut eof, mut err) = (false, None);
                for _ in 0..BGZF_BATCH_BLOCKS {
                    match read_bgzf_block(reader, &mut batch.data) {
                        Ok(Some(isize)) => batch.blocks.push((batch.data.len(), isize)),
                        Ok(None) => {
                            eof = true;
                            break;
                        }
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }

                let mut st = pool_ref.state.lock().unwrap();
                if st.closed {
                    break;
                }
                if !batch.blocks.is_empty() {
                    st.queue.push_back((batch_idx, batch));
                    st.in_flight += 1;
                    pool_ref.cv_not_empty.notify_one();
                    batch_idx += 1;
                }
                if let Some(e) = err {
                    pool_ref.close_locked(&mut st);
                    drop(st);
                    let _ = tx_err.send((usize::MAX, Err(e)));
                    break;
                }
                // Read ahead without the lock, so workers and the writer are not blocked on I/O.
                drop(st);
                if eof || matches!(reader.fill_buf(), Ok([])) {
                    pool_ref.close();
                    break;
                }
            }
        });

        for _ in 0..threads {
            let tx_out = tx_out.clone();
            scope.spawn(move || {
                let mut decoder = Box::new(Decoder::new(Format::Gzip));
                loop {
                    let (item, pooled_buf) = {
                        let mut st = pool_ref.state.lock().unwrap();
                        while st.queue.is_empty() && !st.closed {
                            st = pool_ref.cv_not_empty.wait(st).unwrap();
                        }
                        let item = st.queue.pop_front();
                        let buf = item.as_ref().and_then(|_| st.out_pool.pop());
                        (item, buf)
                    };
                    let Some((idx, batch)) = item else {
                        break;
                    };
                    let total_out: usize = batch.blocks.iter().map(|&(_, isize)| isize).sum();
                    let mut buf = pooled_buf.unwrap_or_else(|| {
                        vec![0u8; total_out.max(BGZF_BATCH_BLOCKS * 65536)]
                    });
                    if buf.len() < total_out {
                        buf.resize(total_out, 0);
                    }
                    let (mut in_off, mut out_off, mut res) = (0usize, 0usize, Ok(()));
                    for &(in_end, isize) in &batch.blocks {
                        if let Err(e) = decode_bgzf_block_oneshot(
                            &mut decoder,
                            &batch.data[in_off..in_end],
                            &mut buf[out_off..],
                            isize,
                        ) {
                            res = Err(e);
                            break;
                        }
                        in_off = in_end;
                        out_off += isize;
                    }
                    {
                        let mut st = pool_ref.state.lock().unwrap();
                        if st.in_pool.len() < pool_ref.max_in_flight + 2 {
                            st.in_pool.push(batch);
                        }
                    }
                    if tx_out.send((idx, res.map(|()| (buf, total_out)))).is_err() {
                        pool_ref.close();
                        break;
                    }
                }
            });
        }
        drop(tx_out);

        let mut next_idx = 0usize;
        let mut pending: BTreeMap<usize, io::Result<(Vec<u8>, usize)>> = BTreeMap::new();
        let mut drain_err: Option<io::Error> = None;
        while let Ok((idx, res)) = rx_out.recv() {
            if idx == usize::MAX {
                let Err(e) = res else { unreachable!() };
                drain_err = Some(e);
                break;
            }
            if idx != next_idx {
                pending.insert(idx, res);
                continue;
            }
            let mut cur = Some(res);
            while let Some(item) = cur {
                let (buf, len) = match item {
                    Ok(c) => c,
                    Err(e) => {
                        drain_err = Some(e);
                        break;
                    }
                };
                if len > 0
                    && let Err(e) = on_chunk(&buf[..len])
                {
                    drain_err = Some(e);
                    break;
                }
                {
                    let mut st = pool.state.lock().unwrap();
                    if st.out_pool.len() < pool.max_in_flight + 2 {
                        st.out_pool.push(buf);
                    }
                    st.in_flight -= 1;
                    pool.cv_not_full.notify_one();
                }
                next_idx += 1;
                cur = pending.remove(&next_idx);
            }
            if drain_err.is_some() {
                break;
            }
        }
        pool.close();
        drop(rx_out);
        if let Some(e) = drain_err {
            return Err(e);
        }
        Ok(())
    })
}

/// Decompressed input format detected by peeking the stream header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputFormat {
    Vcf,
    Bcf,
}

enum InputKind<'a> {
    Plain(Box<dyn BufRead + Send + 'a>),
    Gzip(MultiGzipReader<Box<dyn BufRead + Send + 'a>>),
    Bgzf {
        inner: Box<dyn BufRead + Send + 'a>,
        threads: usize,
    },
}

/// Auto-detecting buffered reader for plain text, gzip, and BGZF inputs (VCF or BCF2).
pub struct InputReader<'a> {
    kind: InputKind<'a>,
    prefix: Vec<u8>,
    cached_format: Option<InputFormat>,
}

impl<'a> InputReader<'a> {
    pub fn from_path(path: &Path, threads: usize) -> io::Result<Self> {
        Self::from_read(Box::new(File::open(path)?), threads)
    }

    pub fn from_stdin(threads: usize) -> io::Result<Self> {
        Self::from_read(Box::new(io::stdin()), threads)
    }

    pub fn from_read(reader: Box<dyn Read + Send + 'a>, threads: usize) -> io::Result<Self> {
        let mut buf: Box<dyn BufRead + Send + 'a> =
            Box::new(BufReader::with_capacity(BUF_LEN, reader));
        let peek = buf.fill_buf()?;
        let kind = if peek.len() >= 2 && peek[..2] == GZIP_MAGIC {
            if parse_bgzf_block_size(peek).is_some() {
                InputKind::Bgzf {
                    inner: buf,
                    threads: threads.max(1),
                }
            } else {
                InputKind::Gzip(MultiGzipReader::new(buf))
            }
        } else {
            InputKind::Plain(buf)
        };
        Ok(Self {
            kind,
            prefix: Vec::new(),
            cached_format: None,
        })
    }

    /// Peeks the first 5 decompressed bytes (buffering them for subsequent streaming)
    /// to classify the input as VCF or BCF2 (`BCF\x02\x01` / `BCF\x02\x02`).
    pub fn peek_format(&mut self) -> io::Result<InputFormat> {
        if let Some(fmt) = self.cached_format {
            return Ok(fmt);
        }
        match &mut self.kind {
            InputKind::Plain(r) => {
                while self.prefix.len() < 5 {
                    let avail = r.fill_buf()?;
                    if avail.is_empty() {
                        break;
                    }
                    let take = avail.len().min(64 * 1024);
                    self.prefix.extend_from_slice(&avail[..take]);
                    r.consume(take);
                }
            }
            InputKind::Gzip(r) => {
                r.read_prefix(&mut self.prefix, 5)?;
            }
            InputKind::Bgzf { inner, .. } => {
                let mut decoder = Box::new(Decoder::new(Format::Gzip));
                let mut blk = Vec::with_capacity(64 * 1024);
                let mut out = vec![0u8; BGZF_MAX_BLOCK];
                while self.prefix.len() < 5 {
                    blk.clear();
                    let Some(isize) = read_bgzf_block(inner, &mut blk)? else {
                        break;
                    };
                    if isize == 0 {
                        continue;
                    }
                    decode_bgzf_block_oneshot(&mut decoder, &blk, &mut out, isize)?;
                    self.prefix.extend_from_slice(&out[..isize]);
                }
            }
        }
        let fmt = if self.prefix.starts_with(b"BCF") {
            if self.prefix.len() < 5 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BCF header",
                ));
            }
            if self.prefix[3] != 2 || (self.prefix[4] != 1 && self.prefix[4] != 2) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "unsupported BCF version {}.{}; only BCF 2.1 and 2.2 are supported",
                        self.prefix[3], self.prefix[4]
                    ),
                ));
            }
            InputFormat::Bcf
        } else {
            InputFormat::Vcf
        };
        self.cached_format = Some(fmt);
        Ok(fmt)
    }

    /// Streams raw decompressed byte chunks directly to `on_chunk`.
    #[inline]
    pub fn for_each_chunk(
        &mut self,
        mut on_chunk: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        if !self.prefix.is_empty() {
            let pre = std::mem::take(&mut self.prefix);
            on_chunk(&pre)?;
        }
        match &mut self.kind {
            InputKind::Plain(r) => for_each_buf_chunk(r, on_chunk),
            InputKind::Gzip(r) => r.for_each_chunk(on_chunk),
            InputKind::Bgzf { inner, threads } if *threads <= 1 => {
                for_each_bgzf_chunk_seq(inner, on_chunk)
            }
            InputKind::Bgzf { inner, threads } => {
                for_each_bgzf_chunk_parallel(inner, *threads, on_chunk)
            }
        }
    }
}
