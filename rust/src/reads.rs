//! Read input: sequences from FASTA or FASTQ, gzipped or not, uppercased, and with
//! `next_record` the whole records as they are in the file too (for writing reads back out; see
//! readio.rs). Adapted from shifia's reader.

use flate2::bufread::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

/// how far a pass over read files has got, for progress bars: bytes of the files on disk
/// read so far, and reads. Raised by the reading threads as they go, so what they show at any
/// moment depends on timing: nothing that decides what a run does may read them (the sketch's
/// sizing uses SeqReader::position()).
#[derive(Default)]
pub struct Progress {
    pub bytes: AtomicU64,
    pub reads: AtomicU64,
}

impl Progress {
    pub fn reset(&self) {
        for c in [&self.bytes, &self.reads] {
            c.store(0, Ordering::Relaxed);
        }
    }
}

/// a file that counts the bytes read from it: into a Progress (shared by all the files of a
/// pass, for progress bars) and into `read`, its own count
struct Counting {
    inner: File,
    progress: Option<Arc<Progress>>,
    read: u64,
}

impl Read for Counting {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if let Some(p) = &self.progress {
            p.bytes.fetch_add(n as u64, Ordering::Relaxed);
        }
        self.read += n as u64;
        Ok(n)
    }
}

/// decompresses on a thread of its own, a chunk ahead, so inflating and parsing (and
/// everything done with the reads) overlap rather than take turns. Each chunk comes with the
/// offset in the gzipped file the decompressor had reached at its end, so the reader knows
/// where in the file what it's handing out came from (`offset`), whatever the two threads'
/// timing: the same every run, which sizing the sketch from the input depends on.
struct Inflating {
    chunks: std::sync::mpsc::Receiver<io::Result<(Vec<u8>, u64)>>,
    current: Vec<u8>,
    at: usize,
    // file offsets at the current chunk's start and end
    span: (u64, u64),
    // the file offset of the bytes handed out so far, about (within the current chunk, by
    // the share of it handed out); read by SeqReader::position()
    offset: Arc<AtomicU64>,
}

impl Inflating {
    const CHUNK: usize = 4 << 20;

    fn new(mut source: MultiGzDecoder<BufReader<Counting>>) -> Self {
        let (tx, rx) = std::sync::mpsc::sync_channel(4);
        std::thread::spawn(move || {
            loop {
                let mut buf = vec![0u8; Self::CHUNK];
                let mut filled = 0;
                let result = loop {
                    match source.read(&mut buf[filled..]) {
                        Ok(0) => break Ok(()),
                        Ok(n) => {
                            filled += n;
                            if filled == buf.len() {
                                break Ok(());
                            }
                        }
                        Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                        Err(e) => break Err(e),
                    }
                };
                buf.truncate(filled);
                let last = filled < Self::CHUNK;
                let failed = result.is_err();
                // bytes read from the file, less those still waiting in its buffer
                let raw = source.get_ref();
                let at = raw.get_ref().read - raw.buffer().len() as u64;
                let msg = result.map(|_| (buf, at));
                // the reader is gone (dropped early): stop
                if tx.send(msg).is_err() || last || failed {
                    break;
                }
            }
        });
        Inflating {
            chunks: rx,
            current: Vec::new(),
            at: 0,
            span: (0, 0),
            offset: Default::default(),
        }
    }
}

impl Read for Inflating {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.at == self.current.len() {
            match self.chunks.recv() {
                Ok(Ok((chunk, end))) => {
                    self.span = (self.span.1, end);
                    if chunk.is_empty() {
                        self.offset.store(end, Ordering::Relaxed);
                        return Ok(0);
                    }
                    self.current = chunk;
                    self.at = 0;
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => return Ok(0), // all sent
            }
        }
        let n = buf.len().min(self.current.len() - self.at);
        buf[..n].copy_from_slice(&self.current[self.at..self.at + n]);
        self.at += n;
        let (start, end) = self.span;
        let within = (end - start) as u128 * self.at as u128 / self.current.len() as u128;
        self.offset.store(start + within as u64, Ordering::Relaxed);
        Ok(n)
    }
}

#[derive(PartialEq)]
enum Format {
    Fasta,
    Fastq,
    Empty,
}

pub struct SeqReader {
    input: Box<dyn BufRead + Send>,
    format: Format,
    line: Vec<u8>,
    pending_header: bool, // fasta: a header line was just read
    path: String,
    progress: Option<Arc<Progress>>,
    parsed: u64, // bytes of lines read so far
    // gzipped input: the file offset of what the decompressor has handed over (see Inflating)
    gz_offset: Option<Arc<AtomicU64>>,
}

fn bad(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

impl SeqReader {
    pub fn open(path: &str, progress: Option<Arc<Progress>>) -> io::Result<Self> {
        let file = Counting {
            inner: File::open(path)?,
            progress: progress.clone(),
            read: 0,
        };
        let mut raw = BufReader::with_capacity(1 << 20, file);
        let gz = raw.fill_buf()?.starts_with(&[0x1f, 0x8b]);
        let mut gz_offset = None;
        let mut input: Box<dyn BufRead + Send> = if gz {
            let inflating = Inflating::new(MultiGzDecoder::new(raw));
            gz_offset = Some(inflating.offset.clone());
            Box::new(BufReader::with_capacity(1 << 20, inflating))
        } else {
            Box::new(raw)
        };
        // past any leading blank lines
        let format = loop {
            let head = input.fill_buf()?;
            match head.first() {
                None => break Format::Empty,
                Some(b'\n') | Some(b'\r') | Some(b' ') | Some(b'\t') => input.consume(1),
                Some(b'>') => break Format::Fasta,
                Some(b'@') => break Format::Fastq,
                Some(_) => {
                    return Err(bad(format!(
                        "'{path}' doesn't look like fasta or fastq format."
                    )));
                }
            }
        };
        let mut r = SeqReader {
            input,
            format,
            line: Vec::new(),
            pending_header: false,
            path: path.to_string(),
            progress,
            parsed: 0,
            gz_offset,
        };
        if r.format == Format::Fasta {
            r.read_line()?;
            r.pending_header = true;
        }
        Ok(r)
    }

    fn read_line(&mut self) -> io::Result<usize> {
        self.line.clear();
        let n = self.input.read_until(b'\n', &mut self.line)?;
        self.parsed += n as u64;
        Ok(n)
    }

    /// about how many bytes of the file on disk the records handed out so far came from: for a
    /// plain file the bytes of the lines read; for a gzipped one the offset in the file of what
    /// the decompressor has handed over (up to a buffer ahead of the lines read). The same at
    /// the same record every run, unlike Progress's counts, which other threads raise.
    pub fn position(&self) -> u64 {
        match &self.gz_offset {
            Some(o) => o.load(Ordering::Relaxed),
            None => self.parsed,
        }
    }

    /// the next sequence into `seq` (cleared first); false at the end of the file
    pub fn next_seq(&mut self, seq: &mut Vec<u8>) -> io::Result<bool> {
        self.next(seq, None)
    }

    /// the next record: its sequence into `seq` and the whole record as in the file (header,
    /// sequence, and for fastq the '+' line and qualities, each line with its newline) into
    /// `raw` (both cleared first); false at the end of the file
    pub fn next_record(&mut self, seq: &mut Vec<u8>, raw: &mut Vec<u8>) -> io::Result<bool> {
        raw.clear();
        self.next(seq, Some(raw))
    }

    fn next(&mut self, seq: &mut Vec<u8>, raw: Option<&mut Vec<u8>>) -> io::Result<bool> {
        seq.clear();
        let got = match self.format {
            Format::Empty => false,
            Format::Fasta => self.next_fasta(seq, raw)?,
            Format::Fastq => self.next_fastq(seq, raw)?,
        };
        seq.make_ascii_uppercase();
        Ok(got)
    }

    /// the current line onto `raw`, ending in a newline even if the file's last line has none
    fn keep_line(line: &[u8], raw: &mut Option<&mut Vec<u8>>) {
        if let Some(r) = raw {
            r.extend_from_slice(line);
            if line.last() != Some(&b'\n') {
                r.push(b'\n');
            }
        }
    }

    fn next_fasta(&mut self, seq: &mut Vec<u8>, mut raw: Option<&mut Vec<u8>>) -> io::Result<bool> {
        if !self.pending_header {
            return Ok(false);
        }
        self.pending_header = false;
        Self::keep_line(&self.line, &mut raw);
        loop {
            if self.read_line()? == 0 {
                break;
            }
            if self.line.first() == Some(&b'>') {
                self.pending_header = true;
                break;
            }
            Self::keep_line(&self.line, &mut raw);
            seq.extend_from_slice(self.line.trim_ascii());
        }
        Ok(true)
    }

    fn next_fastq(&mut self, seq: &mut Vec<u8>, mut raw: Option<&mut Vec<u8>>) -> io::Result<bool> {
        loop {
            if self.read_line()? == 0 {
                return Ok(false);
            }
            if !self.line.trim_ascii().is_empty() {
                break;
            }
        }
        if self.line.first() != Some(&b'@') {
            let near = String::from_utf8_lossy(&self.line[..self.line.len().min(60)])
                .trim()
                .to_string();
            return Err(bad(format!(
                "Unexpected fastq format in '{}' near: {near}",
                self.path
            )));
        }
        Self::keep_line(&self.line, &mut raw);
        // sequence line(s) up to the '+' line, then as many quality characters as bases
        loop {
            if self.read_line()? == 0 {
                return Err(bad(format!(
                    "A fastq record in '{}' ends early.",
                    self.path
                )));
            }
            Self::keep_line(&self.line, &mut raw);
            if self.line.first() == Some(&b'+') {
                break;
            }
            seq.extend_from_slice(self.line.trim_ascii());
        }
        let mut quals = 0;
        while quals < seq.len() {
            if self.read_line()? == 0 {
                return Err(bad(format!(
                    "A fastq record in '{}' ends early.",
                    self.path
                )));
            }
            Self::keep_line(&self.line, &mut raw);
            quals += self.line.trim_ascii().len();
        }
        Ok(true)
    }

    pub fn is_fastq(&self) -> bool {
        self.format == Format::Fastq
    }

    /// up to n sequences; fewer only at the end of the file
    pub fn batch(&mut self, n: usize) -> io::Result<Vec<Vec<u8>>> {
        let mut out = Vec::with_capacity(n);
        let mut seq = Vec::new();
        while out.len() < n && self.next_seq(&mut seq)? {
            out.push(std::mem::take(&mut seq));
        }
        if let Some(p) = &self.progress {
            p.reads.fetch_add(out.len() as u64, Ordering::Relaxed);
        }
        Ok(out)
    }
}
