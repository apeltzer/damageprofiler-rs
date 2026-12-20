//! Reference sequences from a FASTA file.
//!
//! The engine needs reference bases in three situations: a read has no usable
//! `MD` tag, the flanking bases of an alignment are wanted, or (later) a CRAM
//! file has to be decoded. [`ReferenceProvider`] is the interface for that and
//! [`IndexedFasta`] the implementation for a FASTA file on disk.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::fasta;

/// Why reference bases could not be delivered.
#[derive(Debug, thiserror::Error)]
pub enum ReferenceError {
    /// The FASTA file could not be opened.
    #[error("cannot open the reference {}: {source}", path.display())]
    Open {
        /// The FASTA file.
        path: PathBuf,
        /// The underlying error.
        source: io::Error,
    },
    /// The index next to the FASTA file is unreadable, or none could be built.
    #[error("cannot index the reference {}: {reason}", path.display())]
    Index {
        /// The FASTA file.
        path: PathBuf,
        /// What went wrong.
        reason: String,
    },
    /// The reference has no sequence of this name.
    #[error("the reference has no sequence named {0}")]
    UnknownSequence(String),
    /// A sequence could not be read.
    #[error("cannot read sequence {name} from the reference: {source}")]
    Read {
        /// Name of the sequence.
        name: String,
        /// The underlying error.
        source: io::Error,
    },
}

/// A source of reference sequences, shared between threads.
pub trait ReferenceProvider: Send + Sync {
    /// The whole sequence called `name`, byte for byte as stored: lowercase and
    /// ambiguity codes are kept, line ends are not part of it.
    ///
    /// The result is shared, so a caller that works through reads of one
    /// sequence should hold on to it instead of asking again for every read.
    fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError>;

    /// Length of the sequence called `name`, if there is one. Does not read it.
    fn length(&self, name: &[u8]) -> Option<u64>;

    /// Appends the bases `start..end` (0-based, end exclusive) of the sequence
    /// called `name` to `out`, as [`sequence`](Self::sequence) would give
    /// them. For input that is not sorted by position, where a read seldom
    /// lies on the sequence of the read before it.
    ///
    /// The range must lie within the sequence. The default cuts it from the
    /// whole sequence.
    fn region(
        &self,
        name: &[u8],
        start: u64,
        end: u64,
        out: &mut Vec<u8>,
    ) -> Result<(), ReferenceError> {
        let sequence = self.sequence(name)?;
        out.extend_from_slice(&sequence[start as usize..end as usize]);
        Ok(())
    }
}

/// Reference sequences held in memory, for tests and small references.
#[derive(Clone, Debug, Default)]
pub struct MemoryReference(HashMap<Vec<u8>, Arc<[u8]>>);

impl MemoryReference {
    /// An empty set of sequences.
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds or replaces a sequence.
    pub fn insert(&mut self, name: &[u8], sequence: &[u8]) {
        self.0.insert(name.to_vec(), Arc::from(sequence));
    }
}

impl ReferenceProvider for MemoryReference {
    fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError> {
        self.0
            .get(name)
            .cloned()
            .ok_or_else(|| ReferenceError::UnknownSequence(String::from_utf8_lossy(name).into()))
    }

    fn length(&self, name: &[u8]) -> Option<u64> {
        self.0.get(name).map(|s| s.len() as u64)
    }
}

struct Inner {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
    /// The bytes of the file read last, lines and their endings.
    scratch: Vec<u8>,
    /// The sequence read last. Reads of a coordinate-sorted file ask for one
    /// sequence after the other, so one entry is enough for them.
    cached: Option<(Vec<u8>, Arc<[u8]>)>,
}

/// A FASTA file read one sequence at a time through its `.fai` index.
///
/// The file is never loaded whole. A sequence is read when it is first asked
/// for and kept until another one is asked for, so memory use is bounded by the
/// longest sequence (plus what callers still hold).
///
/// When there is no `.fai` file next to the FASTA, the index is built in memory
/// by reading the file once; nothing is written. That needs an uncompressed
/// file. A bgzip-compressed FASTA needs both its `.fai` and its `.gzi` file.
pub struct IndexedFasta {
    path: PathBuf,
    /// The line of the index for each sequence, by name.
    records: HashMap<Vec<u8>, fasta::fai::Record>,
    inner: Mutex<Inner>,
}

impl std::fmt::Debug for IndexedFasta {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("IndexedFasta")
            .field("path", &self.path)
            .field("sequences", &self.records.len())
            .finish_non_exhaustive()
    }
}

fn is_compressed(path: &Path) -> bool {
    matches!(
        path.extension().and_then(|e| e.to_str()),
        Some("gz" | "bgz")
    )
}

fn index_path(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(".fai");
    PathBuf::from(name)
}

fn build_index(path: &Path) -> Result<fasta::fai::Index, ReferenceError> {
    let index_error = |reason: String| ReferenceError::Index {
        path: path.to_owned(),
        reason,
    };
    if is_compressed(path) {
        return Err(index_error(format!(
            "a compressed FASTA needs its index files; create them with `samtools faidx {}`",
            path.display()
        )));
    }
    let file = File::open(path).map_err(|source| ReferenceError::Open {
        path: path.to_owned(),
        source,
    })?;
    index_fasta(BufReader::new(file)).map_err(|e| index_error(e.to_string()))
}

/// One line of a FASTA file, without its bytes.
struct Line {
    /// Bytes of the line, its line feed included.
    width: u64,
    /// Bytes before the line ending, which is a line feed or a carriage return
    /// and a line feed.
    bases: u64,
    /// Whether the line holds spaces and tabs only, and at least one of them.
    spaces_only: bool,
    /// Whether the line ends with a line feed; only the last line of a file may not.
    has_line_feed: bool,
}

/// Reads one line, which may be longer than memory allows to hold, without
/// keeping it. `None` at the end of the input.
fn skip_line<R: BufRead>(reader: &mut R) -> io::Result<Option<Line>> {
    let mut width = 0u64;
    let mut last = None;
    let mut spaces_only = true;
    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            if width == 0 {
                return Ok(None);
            }
            let bases = width - u64::from(last == Some(b'\r'));
            return Ok(Some(Line {
                width,
                bases,
                spaces_only: spaces_only && bases > 0,
                has_line_feed: false,
            }));
        }
        let (taken, found) = match memchr::memchr(b'\n', buf) {
            Some(at) => (at + 1, true),
            None => (buf.len(), false),
        };
        let content = &buf[..taken - usize::from(found)];
        spaces_only &= content.iter().all(|&b| b == b' ' || b == b'\t');
        if let Some(&byte) = content.last() {
            last = Some(byte);
        }
        width += taken as u64;
        reader.consume(taken);
        if found {
            let bases = width - 1 - u64::from(last == Some(b'\r'));
            return Ok(Some(Line {
                width,
                bases,
                spaces_only: spaces_only && bases > 0,
                has_line_feed: true,
            }));
        }
    }
}

/// The `.fai` index of an uncompressed FASTA file, by the rules that
/// samtools 1.25 follows, as recorded in `tests/golden/samtools/faidx-*`.
///
/// Every line of a sequence but the last has the bases and the bytes of the
/// first; the last may have fewer bases. Blank lines may follow the last line
/// of a sequence, before the next `>` or the end of the file, and are not part
/// of it. A blank line or a shorter line with bases after it, a longer line, a
/// line of other bytes with as many bases, and a line of spaces are errors,
/// because no line of an index can describe them. The name of a sequence ends
/// at the first space or tab of its header line.
fn index_fasta<R: BufRead>(mut reader: R) -> io::Result<fasta::fai::Index> {
    let invalid = |reason: String| io::Error::new(io::ErrorKind::InvalidData, reason);
    let mut records = Vec::new();
    let mut offset = 0u64;
    let mut line = 0u64;
    let mut header = Vec::new();
    loop {
        let buf = reader.fill_buf()?;
        let Some(&first) = buf.first() else {
            break;
        };
        if first != b'>' {
            return Err(invalid(format!(
                "line {}: a FASTA file has `>` and a name before each sequence",
                line + 1
            )));
        }
        header.clear();
        offset += reader.read_until(b'\n', &mut header)? as u64;
        line += 1;
        let name: Vec<u8> = header[1..]
            .iter()
            .copied()
            .take_while(|b| !matches!(b, b' ' | b'\t' | b'\r' | b'\n'))
            .collect();
        let shown = String::from_utf8_lossy(&name).into_owned();
        if name.is_empty() {
            return Err(invalid(format!("line {line}: a sequence without a name")));
        }
        let start = offset;
        let mut length = 0u64;
        // Bases and bytes of the first line.
        let mut first_line: Option<(u64, u64)> = None;
        let mut shorter = false;
        let mut blank = false;
        loop {
            match reader.fill_buf()?.first() {
                None | Some(b'>') => break,
                Some(_) => {}
            }
            let Some(this) = skip_line(&mut reader)? else {
                break;
            };
            offset += this.width;
            line += 1;
            if this.spaces_only {
                return Err(invalid(format!(
                    "line {line}: a line of spaces in sequence {shown}"
                )));
            }
            if this.bases == 0 {
                blank = true;
                continue;
            }
            if blank {
                return Err(invalid(format!(
                    "line {line}: bases after a blank line in sequence {shown}"
                )));
            }
            if shorter {
                return Err(invalid(format!(
                    "line {line}: bases after a shorter line in sequence {shown}"
                )));
            }
            // The last line of a file may lack its line feed; it counts as if it had one.
            let width = this.width + u64::from(!this.has_line_feed);
            match first_line {
                None => first_line = Some((this.bases, width)),
                Some((bases, _)) if this.bases > bases => {
                    return Err(invalid(format!(
                        "line {line}: {} bases where the first line of sequence {shown} has {bases}",
                        this.bases
                    )));
                }
                Some((bases, _)) if this.bases < bases => shorter = true,
                Some((_, bytes)) if width != bytes => {
                    return Err(invalid(format!(
                        "line {line}: a line ending other than that of the first line of sequence {shown}"
                    )));
                }
                Some(_) => {}
            }
            length += this.bases;
        }
        let Some((bases, bytes)) = first_line else {
            return Err(invalid(format!("sequence {shown} has no bases")));
        };
        let nonzero = |n: u64| std::num::NonZero::new(n).expect("a line with bases");
        records.push(fasta::fai::Record::new(
            name,
            length,
            start,
            nonzero(bases),
            nonzero(bytes),
        ));
    }
    Ok(fasta::fai::Index::from(records))
}

impl IndexedFasta {
    /// Opens a FASTA file, using the `.fai` file next to it when there is one.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, ReferenceError> {
        let path = path.as_ref();
        let fai = index_path(path);
        let index = if fai.is_file() {
            fasta::fai::fs::read(&fai).map_err(|e| ReferenceError::Index {
                path: path.to_owned(),
                reason: format!("{}: {e}", fai.display()),
            })?
        } else {
            build_index(path)?
        };
        let records = index
            .as_ref()
            .iter()
            .map(|record| (record.name().to_vec(), record.clone()))
            .collect();
        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(index)
            .build_from_path(path)
            .map_err(|source| ReferenceError::Open {
                path: path.to_owned(),
                source,
            })?;
        Ok(Self {
            path: path.to_owned(),
            records,
            inner: Mutex::new(Inner {
                reader,
                scratch: Vec::new(),
                cached: None,
            }),
        })
    }

    /// Number of sequences in the file.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Whether the file has no sequence.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// The line of the index for `name`.
    fn record(&self, name: &[u8]) -> Result<&fasta::fai::Record, ReferenceError> {
        self.records.get(name).ok_or_else(|| {
            ReferenceError::UnknownSequence(String::from_utf8_lossy(name).into_owned())
        })
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, Inner> {
        // A panic in another thread while it held the lock leaves the reader at an
        // unknown offset, but every read seeks first, so the state is still usable.
        self.inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
}

/// Bytes read from the file at a time.
const CHUNK: u64 = 1 << 20;

/// Reads bases `start..start + dst.len()` of the sequence of `record` into
/// `dst`, from lines of `line_bases` bases that take `line_width` bytes each
/// in the file. The file is read in chunks of up to [`CHUNK`] bytes through
/// `scratch`, not line by line.
///
/// The bytes between the lines have to be line endings: an index that does not
/// fit the file is an error, not newlines read as bases.
fn read_bases<R: BufRead + Seek>(
    reader: &mut R,
    scratch: &mut Vec<u8>,
    record: &fasta::fai::Record,
    start: u64,
    dst: &mut [u8],
) -> io::Result<()> {
    if dst.is_empty() {
        return Ok(());
    }
    let invalid = |reason: &str| io::Error::new(io::ErrorKind::InvalidData, reason.to_owned());
    let too_far = || invalid("the index gives an offset beyond 2^64");
    let line_bases = record.line_base_count().get();
    let line_width = record.line_width().get();
    let ending = line_width
        .checked_sub(line_bases)
        .ok_or_else(|| invalid("the index gives lines of more bytes than they take"))?;
    let mut column = start % line_bases;
    let offset = (start / line_bases)
        .checked_mul(line_width)
        .and_then(|at| at.checked_add(column))
        .and_then(|at| at.checked_add(record.position()))
        .ok_or_else(too_far)?;
    // The bases and the line endings between them.
    let bases = dst.len() as u64;
    let mut left = ((column + bases - 1) / line_bases)
        .checked_mul(ending)
        .and_then(|endings| endings.checked_add(bases))
        .ok_or_else(too_far)?;
    reader.seek(SeekFrom::Start(offset))?;
    let mut filled = 0;
    // Bytes of a line ending still to skip, while `column == line_bases`.
    let mut skipped = 0;
    while left > 0 {
        let n = left.min(CHUNK) as usize;
        scratch.resize(n, 0);
        reader.read_exact(&mut scratch[..n])?;
        left -= n as u64;
        let mut i = 0;
        while i < n {
            if column == line_bases {
                let k = ((ending - skipped) as usize).min(n - i);
                if !scratch[i..i + k].iter().all(|&b| b == b'\n' || b == b'\r') {
                    return Err(invalid(
                        "the lines of the sequence are not as long as the .fai index says",
                    ));
                }
                i += k;
                skipped += k as u64;
                if skipped == ending {
                    column = 0;
                    skipped = 0;
                }
            } else {
                let k = ((line_bases - column) as usize).min(n - i);
                dst[filled..filled + k].copy_from_slice(&scratch[i..i + k]);
                i += k;
                filled += k;
                column += k as u64;
            }
        }
    }
    Ok(())
}

impl ReferenceProvider for IndexedFasta {
    fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError> {
        let record = self.record(name)?;
        let mut inner = self.lock();
        if let Some((cached, sequence)) = &inner.cached
            && cached == name
        {
            return Ok(Arc::clone(sequence));
        }
        // Drop the previous sequence before reading the next one, so that two are
        // never held at once on behalf of the cache.
        inner.cached = None;
        let read_error = |source| ReferenceError::Read {
            name: String::from_utf8_lossy(name).into_owned(),
            source,
        };
        let length = usize::try_from(record.length())
            .map_err(|e| read_error(io::Error::new(io::ErrorKind::InvalidInput, e)))?;
        // Made at its full size and filled in place: the bases are never held
        // twice, as they would be if they were read into a vector and copied.
        let mut sequence: Arc<[u8]> = std::iter::repeat_n(0, length).collect();
        let bases = Arc::get_mut(&mut sequence)
            .ok_or_else(|| read_error(io::Error::other("a sequence just made is shared")))?;
        let Inner {
            reader, scratch, ..
        } = &mut *inner;
        read_bases(reader.get_mut(), scratch, record, 0, bases).map_err(read_error)?;
        inner.cached = Some((name.to_vec(), Arc::clone(&sequence)));
        Ok(sequence)
    }

    fn length(&self, name: &[u8]) -> Option<u64> {
        self.records.get(name).map(|record| record.length())
    }

    /// Reads only the lines that hold the range, unless the sequence is the
    /// one read last, and keeps nothing.
    fn region(
        &self,
        name: &[u8],
        start: u64,
        end: u64,
        out: &mut Vec<u8>,
    ) -> Result<(), ReferenceError> {
        let record = self.record(name)?;
        let read_error = |source| ReferenceError::Read {
            name: String::from_utf8_lossy(name).into_owned(),
            source,
        };
        let end = end.min(record.length());
        if start >= end {
            return Ok(());
        }
        let mut inner = self.lock();
        if let Some((cached, sequence)) = &inner.cached
            && cached == name
        {
            out.extend_from_slice(&sequence[start as usize..end as usize]);
            return Ok(());
        }
        let length = usize::try_from(end - start)
            .map_err(|e| read_error(io::Error::new(io::ErrorKind::InvalidInput, e)))?;
        let at = out.len();
        out.resize(at + length, 0);
        let Inner {
            reader, scratch, ..
        } = &mut *inner;
        let read = read_bases(reader.get_mut(), scratch, record, start, &mut out[at..]);
        if let Err(source) = read {
            out.truncate(at);
            return Err(read_error(source));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A FASTA file in a fresh directory of its own under the temporary directory.
    fn fasta_file(test: &str, content: &str, fai: Option<&str>) -> PathBuf {
        let name = format!(
            "damageprofiler-core-reference-{}-{test}",
            std::process::id()
        );
        let dir = std::env::temp_dir().join(name);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("reference.fa");
        File::create(&path)
            .unwrap()
            .write_all(content.as_bytes())
            .unwrap();
        if let Some(fai) = fai {
            File::create(index_path(&path))
                .unwrap()
                .write_all(fai.as_bytes())
                .unwrap();
        }
        path
    }

    const TWO: &str = ">one first sequence\nACGTac\ngtNR\n>two\nTTTT\nGG\n";

    #[test]
    fn sequences_are_returned_as_stored() {
        let path = fasta_file("as_stored", TWO, None);
        let fasta = IndexedFasta::open(&path).unwrap();
        assert_eq!(fasta.len(), 2);
        assert_eq!(&*fasta.sequence(b"one").unwrap(), b"ACGTacgtNR");
        assert_eq!(&*fasta.sequence(b"two").unwrap(), b"TTTTGG");
        assert_eq!(&*fasta.sequence(b"one").unwrap(), b"ACGTacgtNR");
        assert_eq!(fasta.length(b"one"), Some(10));
        assert_eq!(fasta.length(b"three"), None);
    }

    #[test]
    fn an_index_file_is_used_when_present() {
        // The index calls the second sequence "renamed"; only the index can say so.
        let fai = "one\t10\t20\t6\t7\nrenamed\t6\t37\t4\t5\n";
        let path = fasta_file("index_file", TWO, Some(fai));
        let fasta = IndexedFasta::open(&path).unwrap();
        assert_eq!(&*fasta.sequence(b"renamed").unwrap(), b"TTTTGG");
        assert!(
            matches!(fasta.sequence(b"two"), Err(ReferenceError::UnknownSequence(n)) if n == "two")
        );
    }

    #[test]
    fn the_same_sequence_is_read_once() {
        let path = fasta_file("read_once", TWO, None);
        let fasta = IndexedFasta::open(&path).unwrap();
        let first = fasta.sequence(b"one").unwrap();
        let second = fasta.sequence(b"one").unwrap();
        assert!(Arc::ptr_eq(&first, &second));
        let _ = fasta.sequence(b"two").unwrap();
        let third = fasta.sequence(b"one").unwrap();
        assert!(!Arc::ptr_eq(&first, &third));
        assert_eq!(first, third);
    }

    /// Every range of every sequence of `fasta`, compared with `expected`.
    fn every_range_is(fasta: &IndexedFasta, expected: &[(&[u8], &[u8])]) {
        for &(name, bases) in expected {
            assert_eq!(&*fasta.sequence(name).unwrap(), bases);
            let length = bases.len() as u64;
            for start in 0..=length {
                for end in start..=length {
                    let mut out = b"x".to_vec();
                    fasta.region(name, start, end, &mut out).unwrap();
                    assert_eq!(&out[1..], &bases[start as usize..end as usize]);
                }
            }
        }
    }

    #[test]
    fn lines_may_end_in_carriage_returns() {
        let text = ">one\r\nACGT\r\nacgt\r\nNR\r\n>two\r\nTTT\r\n";
        let path = fasta_file("crlf", text, None);
        let fasta = IndexedFasta::open(&path).unwrap();
        every_range_is(&fasta, &[(b"one", b"ACGTacgtNR"), (b"two", b"TTT")]);
    }

    #[test]
    fn an_index_that_does_not_fit_the_file_is_an_error() {
        // Lines of four bases, but the index says six; newlines must not be
        // read as bases.
        let text = ">one\nACGT\nACGT\nAC\n";
        let path = fasta_file("stale_index", text, Some("one\t10\t5\t6\t7\n"));
        let fasta = IndexedFasta::open(&path).unwrap();
        let error = fasta.sequence(b"one").unwrap_err();
        assert!(matches!(error, ReferenceError::Read { .. }), "{error}");
        let mut out = b"x".to_vec();
        assert!(fasta.region(b"one", 2, 9, &mut out).is_err());
        assert_eq!(out, b"x", "nothing is left behind");
        // An index whose lines hold more bases than bytes.
        let path = fasta_file("narrow_index", text, Some("one\t10\t5\t5\t4\n"));
        let fasta = IndexedFasta::open(&path).unwrap();
        assert!(fasta.sequence(b"one").is_err());
    }

    #[test]
    fn a_compressed_file_is_read_through_its_gzi_index() {
        use noodles_bgzf as bgzf;
        let text = ">one first\nACGTac\ngtNRAC\nGGT\n>two\nTTTTTT\nGGCCAA\nC\n";
        let fai = "one\t15\t11\t6\t7\ntwo\t13\t34\t6\t7\n";
        let path = fasta_file("compressed", text, None).with_extension("fa.gz");
        // Blocks of five bytes, so that lines and ranges cross them.
        let mut writer = bgzf::io::Writer::new(Vec::new());
        let mut blocks = Vec::new();
        let mut written = 0;
        for chunk in text.as_bytes().chunks(5) {
            writer.write_all(chunk).unwrap();
            writer.flush().unwrap();
            written += chunk.len() as u64;
            blocks.push((writer.position(), written));
        }
        blocks.pop();
        std::fs::write(&path, writer.finish().unwrap()).unwrap();
        std::fs::write(index_path(&path), fai).unwrap();
        let mut gzi = path.as_os_str().to_owned();
        gzi.push(".gzi");
        bgzf::gzi::fs::write(PathBuf::from(gzi), &bgzf::gzi::Index::from(blocks)).unwrap();
        let fasta = IndexedFasta::open(&path).unwrap();
        every_range_is(
            &fasta,
            &[(b"one", b"ACGTacgtNRACGGT"), (b"two", b"TTTTTTGGCCAAC")],
        );
    }

    #[test]
    fn a_region_is_cut_as_the_whole_sequence_would_be() {
        // Lines of four bases, so that ranges start and end within lines and
        // across them.
        let path = fasta_file(
            "region",
            ">one\nACGT\nacgt\nNRAC\nG\n>two\nTTTT\nGG\n",
            None,
        );
        let fasta = IndexedFasta::open(&path).unwrap();
        let mut memory = MemoryReference::new();
        memory.insert(b"one", b"ACGTacgtNRACG");
        memory.insert(b"two", b"TTTTGG");
        for (name, length) in [(&b"one"[..], 13), (&b"two"[..], 6)] {
            for start in 0..=length {
                for end in start..=length {
                    let mut from_file = b"x".to_vec();
                    fasta.region(name, start, end, &mut from_file).unwrap();
                    let mut from_memory = b"x".to_vec();
                    memory.region(name, start, end, &mut from_memory).unwrap();
                    assert_eq!(from_file, from_memory, "{start}..{end}");
                }
            }
        }
        // The same once the sequence is the one read last.
        let _ = fasta.sequence(b"one").unwrap();
        let mut out = Vec::new();
        fasta.region(b"one", 3, 9, &mut out).unwrap();
        assert_eq!(out, b"TacgtN");
        assert!(matches!(
            fasta.region(b"three", 0, 1, &mut out),
            Err(ReferenceError::UnknownSequence(_))
        ));
    }

    /// The index as a `.fai` file has it.
    fn fai_text(index: &fasta::fai::Index) -> String {
        index
            .as_ref()
            .iter()
            .map(|r| {
                format!(
                    "{}\t{}\t{}\t{}\t{}\n",
                    String::from_utf8_lossy(r.name()),
                    r.length(),
                    r.position(),
                    r.line_base_count(),
                    r.line_width()
                )
            })
            .collect()
    }

    /// The index of `bytes` built through a buffer of every size from one byte,
    /// so that lines and headers cross the ends of the buffer; all must agree.
    fn index_through_any_buffer(bytes: &[u8]) -> Result<String, String> {
        let whole = index_fasta(bytes)
            .map(|i| fai_text(&i))
            .map_err(|e| e.to_string());
        for capacity in [1, 2, 3, 5, 8, 13] {
            let small = index_fasta(BufReader::with_capacity(capacity, bytes))
                .map(|i| fai_text(&i))
                .map_err(|e| e.to_string());
            assert_eq!(small, whole, "a buffer of {capacity} bytes");
        }
        whole
    }

    /// Every layout in `tests/fixtures/fasta`, against the index that
    /// samtools 1.25 wrote for it, or its refusal.
    #[test]
    fn the_index_built_in_memory_is_that_of_samtools() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let cases = root.join("tests/golden/samtools");
        let mut seen = 0;
        let mut names: Vec<_> = std::fs::read_dir(&cases)
            .unwrap()
            .map(|e| e.unwrap().file_name().into_string().unwrap())
            .filter(|n| n.starts_with("faidx-"))
            .collect();
        names.sort();
        for name in names {
            let case = cases.join(&name);
            let layout = name.trim_start_matches("faidx-").replace('-', "_");
            let bytes =
                std::fs::read(root.join(format!("tests/fixtures/fasta/{layout}.fa"))).unwrap();
            let provenance: serde_json::Value =
                serde_json::from_slice(&std::fs::read(case.join("provenance.json")).unwrap())
                    .unwrap();
            let ours = index_through_any_buffer(&bytes);
            if provenance["exit_code"] == 0 {
                let theirs = std::fs::read_to_string(case.join("expected/index.fai")).unwrap();
                assert_eq!(ours, Ok(theirs), "{name}");
            } else {
                assert!(
                    ours.is_err(),
                    "{name}: samtools refuses it, we gave {ours:?}"
                );
            }
            seen += 1;
        }
        assert_eq!(seen, 11);
    }

    #[test]
    fn sequences_around_blank_lines_are_read_whole() {
        let text = ">s1 described\nACGTACGT\nACGT\n\n\n>s2\nGGGGCCCC\nGGGGCCCC\n\n>s3\nNA\r\n\r\n";
        let path = fasta_file("blank_lines", text, None);
        let fasta = IndexedFasta::open(&path).unwrap();
        every_range_is(
            &fasta,
            &[
                (b"s1", b"ACGTACGTACGT"),
                (b"s2", b"GGGGCCCCGGGGCCCC"),
                (b"s3", b"NA"),
            ],
        );
    }

    #[test]
    fn a_long_line_is_indexed_without_being_held() {
        let mut text = b">long\n".to_vec();
        text.extend(std::iter::repeat_n(b'A', 100_000));
        text.extend(b"\n");
        text.extend(std::iter::repeat_n(b'C', 3));
        let index = index_fasta(BufReader::with_capacity(64, &text[..])).unwrap();
        assert_eq!(fai_text(&index), "long\t100003\t6\t100000\t100001\n");
    }

    #[test]
    fn what_no_index_can_describe_is_an_error_that_says_where() {
        for (text, message) in [
            (
                "ACGT\n",
                "line 1: a FASTA file has `>` and a name before each sequence",
            ),
            (
                "\n>s1\nACGT\n",
                "line 1: a FASTA file has `>` and a name before each sequence",
            ),
            (
                ">s1\nACGT\n\nACGT\n",
                "line 4: bases after a blank line in sequence s1",
            ),
            (
                ">s1\nACGT\nAC\nACGT\n",
                "line 4: bases after a shorter line in sequence s1",
            ),
            (
                ">s1\nACGT\nACGTA\n",
                "line 3: 5 bases where the first line of sequence s1 has 4",
            ),
            (
                ">s1\nACGT\r\nACGT\nA\n",
                "line 3: a line ending other than that of the first line of sequence s1",
            ),
            (">s1\nACGT\n  \n", "line 3: a line of spaces in sequence s1"),
            (">s1\n>s2\nACGT\n", "sequence s1 has no bases"),
            ("> s1\nACGT\n", "line 1: a sequence without a name"),
        ] {
            let error = index_fasta(text.as_bytes()).unwrap_err();
            assert_eq!(error.to_string(), message, "{text:?}");
        }
        assert_eq!(fai_text(&index_fasta(&b""[..]).unwrap()), "");
    }

    #[test]
    fn errors_name_the_problem() {
        let missing = IndexedFasta::open("/nonexistent/reference.fa").unwrap_err();
        assert!(matches!(missing, ReferenceError::Open { .. }), "{missing}");

        let path = fasta_file("bad_index", TWO, Some("not an index\n"));
        let bad = IndexedFasta::open(&path).unwrap_err();
        assert!(matches!(bad, ReferenceError::Index { .. }), "{bad}");

        let mut memory = MemoryReference::new();
        memory.insert(b"chr1", b"ACGT");
        assert_eq!(&*memory.sequence(b"chr1").unwrap(), b"ACGT");
        assert_eq!(memory.length(b"chr1"), Some(4));
        let unknown = memory.sequence(b"chr2").unwrap_err();
        assert_eq!(
            unknown.to_string(),
            "the reference has no sequence named chr2"
        );
    }
}
