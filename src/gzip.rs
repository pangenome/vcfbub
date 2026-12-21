use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use sirocco::Format;
use sirocco::inflate::Decoder;

/// 256 KiB buffer matches sirocco's optimal streaming decode buffer size.
const BUF_LEN: usize = 256 * 1024;
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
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

    fn for_each_chunk(&mut self, mut on_chunk: impl FnMut(&[u8]) -> io::Result<()>) -> io::Result<()> {
        if self.buf.is_empty() {
            self.buf = vec![0; BUF_LEN];
        }
        loop {
            let input = self.inner.fill_buf()?;
            let input_empty = input.is_empty();
            if input_empty && self.member_done {
                return Ok(());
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
            let out_slice = &self.buf[self.pos..self.pos + out_len];
            self.pos += out_len;
            self.member_done = done;
            self.full = full;
            if !out_slice.is_empty() {
                on_chunk(out_slice)?;
            }
        }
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

/// Auto-detecting buffered reader for plain text, gzip, and BGZF inputs.
pub enum InputReader<'a> {
    Plain(Box<dyn BufRead + 'a>),
    Gzip(MultiGzipReader<Box<dyn BufRead + 'a>>),
    Bgzf(Box<dyn BufRead + 'a>),
}

impl<'a> InputReader<'a> {
    pub fn from_path(path: &Path) -> io::Result<Self> {
        Self::from_read(Box::new(File::open(path)?))
    }

    pub fn from_read(reader: Box<dyn Read + 'a>) -> io::Result<Self> {
        let mut buf: Box<dyn BufRead + 'a> = Box::new(BufReader::with_capacity(BUF_LEN, reader));
        let peek = buf.fill_buf()?;
        if peek.len() >= 2 && peek[..2] == GZIP_MAGIC {
            if parse_bgzf_block_size(peek).is_some() {
                Ok(Self::Bgzf(buf))
            } else {
                Ok(Self::Gzip(MultiGzipReader::new(buf)))
            }
        } else {
            Ok(Self::Plain(buf))
        }
    }

    /// Streams raw decompressed byte chunks directly to `on_chunk`.
    #[inline]
    pub fn for_each_chunk(
        &mut self,
        on_chunk: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        match self {
            Self::Plain(r) => for_each_buf_chunk(r, on_chunk),
            Self::Gzip(r) => r.for_each_chunk(on_chunk),
            Self::Bgzf(r) => for_each_bgzf_chunk_seq(r, on_chunk),
        }
    }
}
