//! Reference sequences from a FASTA file.
//!
//! The engine needs reference bases in three situations: a read has no usable
//! `MD` tag, the flanking bases of an alignment are wanted, or (later) a CRAM
//! file has to be decoded. [`ReferenceProvider`] is the interface for that and
//! [`IndexedFasta`] the implementation for a FASTA file on disk.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::core::Region;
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
    lengths: HashMap<Vec<u8>, u64>,
    inner: Mutex<Inner>,
}

impl std::fmt::Debug for IndexedFasta {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("IndexedFasta")
            .field("path", &self.path)
            .field("sequences", &self.lengths.len())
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
    let mut indexer = fasta::io::Indexer::new(BufReader::new(file));
    let mut records = Vec::new();
    while let Some(record) = indexer
        .index_record()
        .map_err(|e| index_error(e.to_string()))?
    {
        records.push(record);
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
        let lengths = index
            .as_ref()
            .iter()
            .map(|record| (record.name().to_vec(), record.length()))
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
            lengths,
            inner: Mutex::new(Inner {
                reader,
                cached: None,
            }),
        })
    }

    /// Number of sequences in the file.
    pub fn len(&self) -> usize {
        self.lengths.len()
    }

    /// Whether the file has no sequence.
    pub fn is_empty(&self) -> bool {
        self.lengths.is_empty()
    }
}

impl ReferenceProvider for IndexedFasta {
    fn sequence(&self, name: &[u8]) -> Result<Arc<[u8]>, ReferenceError> {
        let printable = || String::from_utf8_lossy(name).into_owned();
        if !self.lengths.contains_key(name) {
            return Err(ReferenceError::UnknownSequence(printable()));
        }
        // A panic in another thread while it held the lock leaves the reader at an
        // unknown offset, but every query seeks first, so the state is still usable.
        let mut inner = self
            .inner
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if let Some((cached, sequence)) = &inner.cached
            && cached == name
        {
            return Ok(Arc::clone(sequence));
        }
        // Drop the previous sequence before reading the next one, so that two are
        // never held at once on behalf of the cache.
        inner.cached = None;
        let region = Region::new(name, ..);
        let record = inner
            .reader
            .query(&region)
            .map_err(|source| ReferenceError::Read {
                name: printable(),
                source,
            })?;
        let sequence: Arc<[u8]> = Arc::from(record.sequence().as_ref());
        inner.cached = Some((name.to_vec(), Arc::clone(&sequence)));
        Ok(sequence)
    }

    fn length(&self, name: &[u8]) -> Option<u64> {
        self.lengths.get(name).copied()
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
