use std::collections::{BTreeMap, VecDeque};
use std::io::{self, Write};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Condvar, Mutex};
use std::thread::JoinHandle;

use sirocco::Format;
use sirocco::deflate::{Encoder, Flush, Level, compress_bound};

pub const BGZF_MAX_BLOCK_SIZE: usize = 65280;
const BGZF_OUT_BATCH: usize = 16;

pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Appends one compliant BGZF block (RFC 1952 + `BC` extra subfield) encoding `raw` (`1..=65280` B).
/// Falls back to a level-0 stored block if the compressed output would exceed 65536 bytes.
pub fn compress_bgzf_block(
    encoder: &mut Encoder,
    stored_fallback: &mut Option<Encoder>,
    raw: &[u8],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    debug_assert!(!raw.is_empty() && raw.len() <= BGZF_MAX_BLOCK_SIZE);
    let start = out.len();
    let max_out = 8 + compress_bound(Format::Gzip, raw.len());
    out.resize(start + max_out, 0);
    encoder.reset();
    let p = encoder.compress(raw, &mut out[start + 8..], Flush::Finish);
    if !p.done {
        return Err(io::Error::other("sirocco deflate exceeded compress_bound"));
    }
    let mut total_len = p.output.len() + 8;
    if total_len > 65536 {
        let enc0 = stored_fallback
            .get_or_insert_with(|| Encoder::new(Format::Gzip, Level::new(0)));
        enc0.reset();
        let p0 = enc0.compress(raw, &mut out[start + 8..], Flush::Finish);
        if !p0.done {
            return Err(io::Error::other(
                "sirocco level-0 deflate exceeded compress_bound",
            ));
        }
        total_len = p0.output.len() + 8;
    }
    let bsize = u16::try_from(total_len - 1)
        .map_err(|_| io::Error::other("BGZF compressed block exceeded 64 KiB"))?;
    // Shift the 10-byte gzip header left by 8 bytes and insert XLEN=6 + BC subfield (zero payload copy).
    out.copy_within(start + 8..start + 18, start);
    out[start + 3] |= 0x04;
    let [lo, hi] = bsize.to_le_bytes();
    out[start + 10..start + 18].copy_from_slice(&[6, 0, b'B', b'C', 2, 0, lo, hi]);
    out.truncate(start + total_len);
    Ok(())
}

struct SyncState {
    out_writer: Box<dyn Write + Send>,
    encoder: Encoder,
    stored_fallback: Option<Encoder>,
    raw: Vec<u8>,
    compressed: Vec<u8>,
}

impl SyncState {
    fn flush_block(&mut self) -> io::Result<()> {
        if self.raw.is_empty() {
            return Ok(());
        }
        self.compressed.clear();
        compress_bgzf_block(
            &mut self.encoder,
            &mut self.stored_fallback,
            &self.raw,
            &mut self.compressed,
        )?;
        self.raw.clear();
        self.out_writer.write_all(&self.compressed)
    }
}

struct RawBatch {
    data: Vec<u8>,
    ends: Vec<usize>,
}

impl RawBatch {
    fn with_capacity() -> Self {
        Self {
            data: Vec::with_capacity(BGZF_OUT_BATCH * BGZF_MAX_BLOCK_SIZE),
            ends: Vec::with_capacity(BGZF_OUT_BATCH),
        }
    }
}

struct OutQueue {
    queue: VecDeque<(usize, RawBatch)>,
    in_pool: Vec<RawBatch>,
    out_pool: Vec<Vec<u8>>,
    in_flight: usize,
    closed: bool,
    aborted: bool,
}

struct OutPool {
    state: Mutex<OutQueue>,
    cv_not_empty: Condvar,
    cv_not_full: Condvar,
    max_in_flight: usize,
}

impl OutPool {
    fn close(&self, abort: bool) {
        let mut st = self.state.lock().unwrap();
        st.closed = true;
        if abort {
            st.aborted = true;
            st.queue.clear();
        }
        self.cv_not_empty.notify_all();
        self.cv_not_full.notify_all();
    }

    fn submit(&self, idx: usize, cur: &mut RawBatch, reuse: bool) -> io::Result<()> {
        let mut st = self.state.lock().unwrap();
        while st.in_flight >= self.max_in_flight && !st.closed {
            st = self.cv_not_full.wait(st).unwrap();
        }
        if st.closed {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "BGZF writer closed early",
            ));
        }
        let next = if reuse {
            let mut b = st.in_pool.pop().unwrap_or_else(RawBatch::with_capacity);
            b.data.clear();
            b.ends.clear();
            b
        } else {
            RawBatch {
                data: Vec::new(),
                ends: Vec::new(),
            }
        };
        let full = std::mem::replace(cur, next);
        st.queue.push_back((idx, full));
        st.in_flight += 1;
        self.cv_not_empty.notify_one();
        Ok(())
    }
}

struct ParallelState {
    pool: Arc<OutPool>,
    cur: RawBatch,
    block_start: usize,
    batch_idx: usize,
    workers: Vec<JoinHandle<()>>,
    flusher: JoinHandle<io::Result<()>>,
}

impl ParallelState {
    fn shutdown(self, wait_flusher: bool) -> io::Result<()> {
        self.pool.close(!wait_flusher);
        for w in self.workers {
            let _ = w.join();
        }
        let res = self.flusher.join();
        if wait_flusher {
            res.map_err(|_| io::Error::other("BGZF flusher thread panicked"))??;
        }
        Ok(())
    }
}

enum WriterInner {
    Sync(Box<SyncState>),
    Parallel(ParallelState),
}

/// BGZF block writer using `sirocco::deflate` with a thread-free fast path for `threads <= 1`
/// and a bounded worker pool for `threads > 1`.
pub struct BgzfWriter {
    inner: Option<WriterInner>,
}

impl BgzfWriter {
    pub fn new<W: Write + Send + 'static>(mut out_writer: W, level: Level, threads: usize) -> Self {
        let threads = threads.max(1);
        if threads == 1 {
            return Self {
                inner: Some(WriterInner::Sync(Box::new(SyncState {
                    out_writer: Box::new(out_writer),
                    encoder: Encoder::new(Format::Gzip, level),
                    stored_fallback: None,
                    raw: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE),
                    compressed: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE + 128),
                }))),
            };
        }

        let max_in_flight = threads * 3;
        let pool = Arc::new(OutPool {
            state: Mutex::new(OutQueue {
                queue: VecDeque::with_capacity(max_in_flight),
                in_pool: Vec::with_capacity(max_in_flight + 2),
                out_pool: Vec::with_capacity(max_in_flight + 2),
                in_flight: 0,
                closed: false,
                aborted: false,
            }),
            cv_not_empty: Condvar::new(),
            cv_not_full: Condvar::new(),
            max_in_flight,
        });
        let (tx_out, rx_out) = sync_channel::<(usize, io::Result<Vec<u8>>)>(max_in_flight);
        let mut workers = Vec::with_capacity(threads);

        for _ in 0..threads {
            let pool = Arc::clone(&pool);
            let tx_out = tx_out.clone();
            workers.push(std::thread::spawn(move || {
                let mut encoder = Encoder::new(Format::Gzip, level);
                let mut stored_fallback = None;
                loop {
                    let (item, pooled_buf) = {
                        let mut st = pool.state.lock().unwrap();
                        while st.queue.is_empty() && !st.closed {
                            st = pool.cv_not_empty.wait(st).unwrap();
                        }
                        if st.aborted {
                            break;
                        }
                        let item = st.queue.pop_front();
                        let buf = item.as_ref().and_then(|_| st.out_pool.pop());
                        (item, buf)
                    };
                    let Some((idx, batch)) = item else { break };
                    let mut buf = pooled_buf.unwrap_or_else(|| {
                        Vec::with_capacity(batch.data.len() + batch.ends.len() * 64)
                    });
                    buf.clear();
                    let mut prev = 0usize;
                    let mut res = Ok(());
                    for &end in &batch.ends {
                        if let Err(e) = compress_bgzf_block(
                            &mut encoder,
                            &mut stored_fallback,
                            &batch.data[prev..end],
                            &mut buf,
                        ) {
                            res = Err(e);
                            break;
                        }
                        prev = end;
                    }
                    {
                        let mut st = pool.state.lock().unwrap();
                        if st.in_pool.len() < pool.max_in_flight + 2 {
                            st.in_pool.push(batch);
                        }
                    }
                    if tx_out.send((idx, res.map(|()| buf))).is_err() {
                        pool.close(true);
                        break;
                    }
                }
            }));
        }
        drop(tx_out);

        let pool_flusher = Arc::clone(&pool);
        let flusher = std::thread::spawn(move || -> io::Result<()> {
            let (mut next_idx, mut err_out) = (0usize, None);
            let mut pending: BTreeMap<usize, io::Result<Vec<u8>>> = BTreeMap::new();
            while let Ok((idx, res)) = rx_out.recv() {
                if idx != next_idx {
                    pending.insert(idx, res);
                    continue;
                }
                let mut cur = Some(res);
                while let Some(item) = cur {
                    let buf = match item {
                        Ok(b) => b,
                        Err(e) => {
                            err_out = Some(e);
                            break;
                        }
                    };
                    let wr = out_writer.write_all(&buf);
                    {
                        let mut st = pool_flusher.state.lock().unwrap();
                        if st.out_pool.len() < pool_flusher.max_in_flight + 2 {
                            st.out_pool.push(buf);
                        }
                        st.in_flight -= 1;
                        pool_flusher.cv_not_full.notify_one();
                    }
                    if let Err(e) = wr {
                        err_out = Some(e);
                        break;
                    }
                    next_idx += 1;
                    cur = pending.remove(&next_idx);
                }
                if err_out.is_some() {
                    break;
                }
            }
            pool_flusher.close(err_out.is_some());
            drop(rx_out);
            if let Some(e) = err_out {
                return Err(e);
            }
            out_writer.write_all(&BGZF_EOF_BLOCK)?;
            out_writer.flush()
        });

        Self {
            inner: Some(WriterInner::Parallel(ParallelState {
                pool,
                cur: RawBatch::with_capacity(),
                block_start: 0,
                batch_idx: 0,
                workers,
                flusher,
            })),
        }
    }

    pub fn finish(&mut self) -> io::Result<()> {
        let Some(inner) = self.inner.take() else {
            return Ok(());
        };
        match inner {
            WriterInner::Sync(mut st) => {
                st.flush_block()?;
                st.out_writer.write_all(&BGZF_EOF_BLOCK)?;
                st.out_writer.flush()
            }
            WriterInner::Parallel(mut st) => {
                if st.cur.data.len() > st.block_start {
                    st.cur.ends.push(st.cur.data.len());
                }
                let submit_err = (!st.cur.ends.is_empty())
                    .then(|| st.pool.submit(st.batch_idx, &mut st.cur, false).err())
                    .flatten();
                st.shutdown(submit_err.is_none())?;
                if let Some(e) = submit_err {
                    return Err(e);
                }
                Ok(())
            }
        }
    }
}

impl Drop for BgzfWriter {
    fn drop(&mut self) {
        if let Some(WriterInner::Parallel(st)) = self.inner.take() {
            let _ = st.shutdown(false);
        }
    }
}

impl Write for BgzfWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let inner = self
            .inner
            .as_mut()
            .ok_or_else(|| io::Error::other("BGZF writer already finished"))?;
        match inner {
            WriterInner::Sync(st) => {
                let mut off = 0usize;
                while off < buf.len() {
                    let take = (BGZF_MAX_BLOCK_SIZE - st.raw.len()).min(buf.len() - off);
                    st.raw.extend_from_slice(&buf[off..off + take]);
                    off += take;
                    if st.raw.len() == BGZF_MAX_BLOCK_SIZE {
                        st.flush_block()?;
                    }
                }
                Ok(buf.len())
            }
            WriterInner::Parallel(st) => {
                let mut off = 0usize;
                while off < buf.len() {
                    let take = (BGZF_MAX_BLOCK_SIZE - (st.cur.data.len() - st.block_start))
                        .min(buf.len() - off);
                    st.cur.data.extend_from_slice(&buf[off..off + take]);
                    off += take;
                    if st.cur.data.len() - st.block_start == BGZF_MAX_BLOCK_SIZE {
                        st.cur.ends.push(st.cur.data.len());
                        st.block_start = st.cur.data.len();
                        if st.cur.ends.len() == BGZF_OUT_BATCH {
                            st.pool.submit(st.batch_idx, &mut st.cur, true)?;
                            st.batch_idx += 1;
                            st.block_start = 0;
                        }
                    }
                }
                Ok(buf.len())
            }
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
