//! Shared part of the I/O library spike (issue M0-08).
//!
//! Both binaries decode every record of a SAM, BAM or CRAM file and feed the same
//! fields to a [`Sink`], so the two libraries do the same work and their results can
//! be compared. Two sinks exist:
//!
//! * [`Touch`] does what a damage profiler does per record, cheaply: it walks the
//!   CIGAR, counts bases, sums qualities and looks up the MD tag. Used for timing.
//! * [`Digest`] hashes every field of every record in order. Two decoders that
//!   print the same digest decoded the same content. Used for correctness.

use std::process::exit;

/// Receives the fields of each record in a fixed order.
pub trait Sink {
    /// Fixed fields. `tid` is -1 and `pos` is 0 when absent; `pos` is 1-based; `mapq` is 255 when absent.
    fn head(&mut self, flags: u16, tid: i32, pos: i64, mapq: u8, name: &[u8]);
    /// Mate fields, with the same conventions for absent values, and the template length.
    fn mate(&mut self, tid: i32, pos: i64, template_length: i64);
    /// One CIGAR operation; `kind` is its SAM character.
    fn cigar(&mut self, kind: u8, len: u32);
    /// One base as an ASCII character.
    fn base(&mut self, base: u8);
    /// One quality as a raw Phred value.
    fn qual(&mut self, qual: u8);
    /// The MD tag, if the record has one.
    fn md(&mut self, md: &[u8]);
    /// One line describing everything seen.
    fn report(&self) -> String;
}

/// Cheap per-record work, modelled on what the profiler needs.
pub struct Touch {
    records: u64,
    with_md: u64,
    acc: u64,
    bases: [u64; 256],
    qual_sum: u64,
}

impl Default for Touch {
    fn default() -> Self {
        Self {
            records: 0,
            with_md: 0,
            acc: 0,
            bases: [0; 256],
            qual_sum: 0,
        }
    }
}

impl Touch {
    /// Adds the counts of another sink, as thread-local accumulators are merged.
    pub fn merge(&mut self, other: &Self) {
        self.records += other.records;
        self.with_md += other.with_md;
        self.acc = self.acc.wrapping_add(other.acc);
        self.qual_sum += other.qual_sum;
        for (mine, theirs) in self.bases.iter_mut().zip(&other.bases) {
            *mine += theirs;
        }
    }
}

impl Sink for Touch {
    #[inline]
    fn head(&mut self, flags: u16, tid: i32, pos: i64, mapq: u8, name: &[u8]) {
        self.records += 1;
        self.acc = self
            .acc
            .wrapping_add(u64::from(flags))
            .wrapping_add(tid as u64)
            .wrapping_add(pos as u64)
            .wrapping_add(u64::from(mapq))
            .wrapping_add(name.len() as u64);
    }

    #[inline]
    fn mate(&mut self, tid: i32, pos: i64, template_length: i64) {
        self.acc = self
            .acc
            .wrapping_add(tid as u64)
            .wrapping_add(pos as u64)
            .wrapping_add(template_length as u64);
    }

    #[inline]
    fn cigar(&mut self, kind: u8, len: u32) {
        self.acc = self.acc.wrapping_add(u64::from(kind) * u64::from(len));
    }

    #[inline]
    fn base(&mut self, base: u8) {
        self.bases[usize::from(base)] += 1;
    }

    #[inline]
    fn qual(&mut self, qual: u8) {
        self.qual_sum += u64::from(qual);
    }

    #[inline]
    fn md(&mut self, md: &[u8]) {
        self.with_md += 1;
        self.acc = self.acc.wrapping_add(md.len() as u64);
    }

    fn report(&self) -> String {
        let total: u64 = self.bases.iter().sum();
        format!(
            "records={} with_md={} bases={} A={} C={} G={} T={} qual_sum={} acc={}",
            self.records,
            self.with_md,
            total,
            self.bases[usize::from(b'A')],
            self.bases[usize::from(b'C')],
            self.bases[usize::from(b'G')],
            self.bases[usize::from(b'T')],
            self.qual_sum,
            self.acc
        )
    }
}

/// FNV-1a over every field of every record. With `skip_md`, the MD tag is left out,
/// because CRAM writers drop it and readers may or may not regenerate it.
pub struct Digest {
    records: u64,
    with_md: u64,
    hash: u64,
    skip_md: bool,
}

impl Digest {
    /// Creates an empty digest.
    pub fn new(skip_md: bool) -> Self {
        Self {
            records: 0,
            with_md: 0,
            hash: 0xcbf2_9ce4_8422_2325,
            skip_md,
        }
    }

    #[inline]
    fn feed(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.hash = (self.hash ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
}

impl Sink for Digest {
    fn head(&mut self, flags: u16, tid: i32, pos: i64, mapq: u8, name: &[u8]) {
        self.records += 1;
        self.feed(b"\n");
        self.feed(&flags.to_le_bytes());
        self.feed(&tid.to_le_bytes());
        self.feed(&pos.to_le_bytes());
        self.feed(&[mapq]);
        self.feed(name);
        self.feed(b"\t");
    }

    fn mate(&mut self, tid: i32, pos: i64, template_length: i64) {
        self.feed(&tid.to_le_bytes());
        self.feed(&pos.to_le_bytes());
        self.feed(&template_length.to_le_bytes());
    }

    fn cigar(&mut self, kind: u8, len: u32) {
        self.feed(&[kind]);
        self.feed(&len.to_le_bytes());
    }

    fn base(&mut self, base: u8) {
        self.feed(&[base]);
    }

    fn qual(&mut self, qual: u8) {
        self.feed(&[qual ^ 0x80]);
    }

    fn md(&mut self, md: &[u8]) {
        self.with_md += 1;
        if !self.skip_md {
            self.feed(b"MD");
            self.feed(md);
        }
    }

    fn report(&self) -> String {
        format!(
            "records={} with_md={} digest={:016x}",
            self.records, self.with_md, self.hash
        )
    }
}

/// What to do, parsed from the command line.
pub struct Args {
    /// Hash every field instead of doing the cheap per-record work.
    pub digest: bool,
    /// Print the records as SAM text instead of feeding a sink.
    pub view: bool,
    /// Leave the MD tag out of the digest.
    pub skip_md: bool,
    /// Input file.
    pub path: String,
    /// Reference FASTA, needed for CRAM.
    pub reference: Option<String>,
    /// Decompression worker threads; 0 decodes on the calling thread.
    pub workers: usize,
}

impl Args {
    /// Parses `<touch|digest|view> <file> [--reference FASTA] [--workers N] [--skip-md]`.
    pub fn parse() -> Self {
        let mut it = std::env::args().skip(1);
        let usage = || -> ! {
            eprintln!(
                "usage: <touch|digest|view> <file> [--reference FASTA] [--workers N] [--skip-md]"
            );
            exit(1)
        };
        let (digest, view) = match it.next().as_deref() {
            Some("touch") => (false, false),
            Some("digest") => (true, false),
            Some("view") => (false, true),
            _ => usage(),
        };
        let Some(path) = it.next() else { usage() };
        let mut args = Self {
            digest,
            view,
            skip_md: false,
            path,
            reference: None,
            workers: 0,
        };
        while let Some(flag) = it.next() {
            match flag.as_str() {
                "--reference" => args.reference = it.next(),
                "--workers" => {
                    args.workers = it
                        .next()
                        .and_then(|n| n.parse().ok())
                        .unwrap_or_else(|| usage())
                }
                "--skip-md" => args.skip_md = true,
                _ => usage(),
            }
        }
        args
    }

    /// True if the file name ends in `.cram`.
    pub fn is_cram(&self) -> bool {
        self.path.ends_with(".cram")
    }
}
