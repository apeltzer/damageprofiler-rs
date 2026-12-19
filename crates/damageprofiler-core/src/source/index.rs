//! The parts of a file that can hold reads of a [`Selection`], as the index
//! next to the file names them.
//!
//! An index is a shortcut and nothing else. What it names is a superset of
//! the reads that are asked for: every read of them is in it, and others are
//! too, because an index knows a BAM file by stretches of 16,384 positions
//! and a CRAM file by slices. Whoever reads the parts asks the selection
//! about every record as if the whole file were read.
//!
//! * `.bai` and `.csi` give, for a stretch of a reference sequence, the
//!   places in the BAM file between which its reads lie
//!   ([`chunks`]).
//! * `.crai` gives, for every slice, the reference sequence, the first
//!   position and the number of positions of its reads, and where its
//!   container begins. A container is read whole or not at all
//!   ([`ranges`], [`Ranges`]).

use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use noodles::bam::bai;
use noodles::bgzf::VirtualPosition;
use noodles::core::Position;
use noodles::cram::crai;
use noodles::csi;
use noodles::csi::binning_index::index::reference_sequence;
use noodles::csi::binning_index::{self, BinningIndex};

use super::Header;
use crate::selection::{Place, Selection};

/// The kinds of index that are looked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    /// Of a BAM file, with bins of any size.
    Csi,
    /// Of a BAM file.
    Bai,
    /// Of a CRAM file.
    Crai,
}

/// The index of the file at `path`, if one lies next to it.
///
/// For `reads.bam` that is the first of `reads.bam.csi`, `reads.csi`,
/// `reads.bam.bai` and `reads.bai` that is a file; for `reads.cram` the first
/// of `reads.cram.crai` and `reads.crai`.
pub(super) fn find(path: &Path, cram: bool) -> Option<(PathBuf, Kind)> {
    let kinds: &[(&str, Kind)] = if cram {
        &[("crai", Kind::Crai)]
    } else {
        &[("csi", Kind::Csi), ("bai", Kind::Bai)]
    };
    kinds.iter().find_map(|&(extension, kind)| {
        let mut appended = OsString::from(path.as_os_str());
        appended.push(".");
        appended.push(extension);
        [PathBuf::from(appended), path.with_extension(extension)]
            .into_iter()
            .find(|index| index != path && index.is_file())
            .map(|index| (index, kind))
    })
}

/// Whether the index was written before the file was last changed. An index
/// of what the file was before leads to other places than those of its reads.
pub(super) fn is_older(index: &Path, file: &Path) -> bool {
    let changed = |path: &Path| fs::metadata(path).and_then(|data| data.modified()).ok();
    matches!((changed(index), changed(file)), (Some(index), Some(file)) if index < file)
}

/// Two places in a BAM file with the records of a selection between them.
pub(super) type Chunk = (VirtualPosition, VirtualPosition);

/// The places in a BAM file between which the reads of a selection lie, in
/// rising order. Two stretches of the file that are less than `gap` bytes of
/// the file apart are one: reading on is quicker than going elsewhere.
///
/// An error says why the index cannot be used; it completes "the index ...".
pub(super) fn chunks(
    index: &Path,
    kind: Kind,
    header: &Header,
    selection: &Selection,
    gap: u64,
) -> Result<Vec<Chunk>, String> {
    let unreadable = |error: io::Error| format!("cannot be read: {error}");
    let mut found = match kind {
        Kind::Csi => chunks_of(
            &csi::fs::read(index).map_err(unreadable)?,
            header,
            selection,
        )?,
        Kind::Bai => chunks_of(
            &bai::fs::read(index).map_err(unreadable)?,
            header,
            selection,
        )?,
        Kind::Crai => unreachable!("the index of a CRAM file names containers"),
    };
    found.sort_unstable();
    let mut joined: Vec<(u64, u64)> = Vec::with_capacity(found.len());
    for (start, end) in found {
        match joined.last_mut() {
            // The upper 48 bits are the place of a block in the file.
            Some(last) if (start >> 16) < (last.1 >> 16).saturating_add(gap) => {
                last.1 = last.1.max(end);
            }
            _ => joined.push((start, end)),
        }
    }
    Ok(joined
        .into_iter()
        .map(|(start, end)| (VirtualPosition::from(start), VirtualPosition::from(end)))
        .collect())
}

/// The places of [`chunks`] as an index of either kind gives them, neither
/// sorted nor joined.
fn chunks_of<I: reference_sequence::Index>(
    index: &binning_index::Index<I>,
    header: &Header,
    selection: &Selection,
) -> Result<Vec<(u64, u64)>, String> {
    let sequences = index.reference_sequences();
    if sequences.len() != header.references.len() {
        return Err(format!(
            "is that of a file with {} reference {}, and the input has {}",
            sequences.len(),
            if sequences.len() == 1 {
                "sequence"
            } else {
                "sequences"
            },
            header.references.len()
        ));
    }
    let (min_shift, depth) = (u32::from(index.min_shift()), u32::from(index.depth()));
    // An index has a bin for every stretch of 2^min_shift positions, eight
    // of them in a bin of the next level, and so on for `depth` levels.
    let most = 1u64
        .checked_shl(min_shift + 3 * depth)
        .filter(|&most| most <= 1 << 62)
        .ok_or_else(|| "has bins of a size that makes no sense".to_owned())?;
    let mut found = Vec::new();
    for (id, part) in selection.stretches() {
        let reference = &header.references[id as usize];
        if reference.length > most {
            return Err(format!(
                "holds positions up to {most}, and {} has {}",
                String::from_utf8_lossy(&reference.name),
                reference.length
            ));
        }
        // The first and the last position that a read has to reach, from 0.
        let (first, last) = match part {
            None => (0, most - 1),
            // Between two positions: a read over it covers the one before.
            Some((start, end)) if start == end => match start.checked_sub(1) {
                Some(before) => (before, before),
                None => continue,
            },
            Some((start, end)) => (start, end - 1),
        };
        if first >= most {
            continue;
        }
        let last = last.min(most - 1);
        let sequence = &sequences[id as usize];
        let bins = sequence.bins();
        // Nothing before this place overlaps the stretch.
        let from = Position::new(first as usize + 1)
            .map(|start| sequence.min_offset(index.min_shift(), index.depth(), start))
            .map_or(0, u64::from);
        let mut take = |bin: &reference_sequence::Bin| {
            found.extend(
                bin.chunks()
                    .iter()
                    .map(|chunk| (u64::from(chunk.start()), u64::from(chunk.end())))
                    .filter(|&(_, end)| end > from),
            );
        };
        // The bins of every level that the stretch has a position in. The
        // numbers of a level follow those of the level above.
        let mut before = 0u64;
        for level in 0..=depth {
            let shift = min_shift + 3 * (depth - level);
            let (low, high) = (before + (first >> shift), before + (last >> shift));
            if high - low < bins.len() as u64 {
                for id in low..=high {
                    if let Some(bin) = bins.get(&(id as usize)) {
                        take(bin);
                    }
                }
            } else {
                for (&id, bin) in bins {
                    if (low..=high).contains(&(id as u64)) {
                        take(bin);
                    }
                }
            }
            before += 1 << (3 * level);
        }
    }
    Ok(found)
}

/// The parts of a CRAM file that hold the containers with reads of a
/// selection: where each begins and ends, in bytes of the file and in rising
/// order.
///
/// What an index says of a slice is what the slice says of itself, and that
/// is not always where its reads are:
///
/// * A slice that reaches the end of its sequence is taken to go on without
///   end. samtools has a slice end with the sequence when a read of it
///   reaches further, and a region past the end of a sequence chooses such a
///   read.
/// * A slice is taken to hold reads from one position before its first to
///   one after its last, and one that does not say where it is, to hold
///   reads anywhere. No file that was tried needs either: these are for a
///   program that counts a read without an alignment as covering nothing,
///   where it covers the position it is at here.
///
/// An error says why the index cannot be used; it completes "the index ...".
pub(super) fn ranges(
    index: &Path,
    length: u64,
    header: &Header,
    selection: &Selection,
) -> Result<Vec<(u64, u64)>, String> {
    let slices = crai::fs::read(index).map_err(|error| format!("cannot be read: {error}"))?;
    let mut containers: Vec<(u64, bool)> = Vec::with_capacity(slices.len());
    for slice in &slices {
        let chosen = match slice.reference_sequence_id() {
            // Reads on no reference sequence are in no selection.
            None => false,
            Some(id) => {
                if id >= header.references.len() {
                    return Err(format!(
                        "names reference sequence {}, and the input has {}",
                        id + 1,
                        header.references.len()
                    ));
                }
                let (start, end) = match (slice.alignment_start(), slice.alignment_span()) {
                    (Some(start), span) if span > 0 => {
                        let start = usize::from(start) as u64 - 1;
                        let end = start.saturating_add(span as u64).saturating_add(1);
                        let to_the_end = end >= header.references[id].length;
                        (
                            start.saturating_sub(1),
                            if to_the_end { u64::MAX } else { end },
                        )
                    }
                    _ => (0, u64::MAX),
                };
                selection.holds(Place::On {
                    reference_id: id as u32,
                    start,
                    end,
                })
            }
        };
        containers.push((slice.offset(), chosen));
    }
    // A container with several slices is named once for each; it is read if
    // one of them is chosen, which sorts last.
    containers.sort_unstable();
    containers.dedup_by(|next, kept| {
        let same = next.0 == kept.0;
        if same {
            kept.1 |= next.1;
        }
        same
    });
    if let Some(&(last, _)) = containers.last()
        && last >= length
    {
        return Err(format!(
            "names a container at byte {last}, and the input has {length} bytes"
        ));
    }
    let mut ranges: Vec<(u64, u64)> = Vec::new();
    for (at, &(start, chosen)) in containers.iter().enumerate() {
        if !chosen {
            continue;
        }
        // What closes the file follows the last container, and is read with
        // it as it is when the whole file is read.
        let end = containers.get(at + 1).map_or(length, |next| next.0);
        match ranges.last_mut() {
            Some(last) if last.1 == start => last.1 = end,
            _ => ranges.push((start, end)),
        }
    }
    Ok(ranges)
}

/// Some parts of a file, one after the other, as if they were all of it.
pub(super) struct Ranges {
    file: BufReader<File>,
    ranges: std::vec::IntoIter<(u64, u64)>,
    /// How many bytes of the part that is being read are left.
    left: u64,
}

impl Ranges {
    /// The parts of `file` from each start to each end, in bytes.
    pub(super) fn new(file: File, ranges: Vec<(u64, u64)>) -> Self {
        Self {
            file: BufReader::with_capacity(1 << 16, file),
            ranges: ranges.into_iter(),
            left: 0,
        }
    }
}

impl Read for Ranges {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let ready = self.fill_buf()?;
        let n = ready.len().min(buffer.len());
        buffer[..n].copy_from_slice(&ready[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for Ranges {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.left == 0 {
            let Some((start, end)) = self.ranges.next() else {
                return Ok(&[]);
            };
            self.file.seek(SeekFrom::Start(start))?;
            self.left = end.saturating_sub(start);
        }
        let ready = self.file.fill_buf()?;
        let n = ready
            .len()
            .min(usize::try_from(self.left).unwrap_or(usize::MAX));
        Ok(&ready[..n])
    }

    fn consume(&mut self, amount: usize) {
        self.file.consume(amount);
        self.left = self.left.saturating_sub(amount as u64);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A fresh directory of its own under the temporary directory.
    fn scratch(test: &str) -> PathBuf {
        let name = format!("damageprofiler-core-index-{}-{test}", std::process::id());
        let directory = std::env::temp_dir().join(name);
        let _ = fs::remove_dir_all(&directory);
        fs::create_dir_all(&directory).expect("a directory");
        directory
    }

    #[test]
    fn parts_of_a_file_are_read_as_one() {
        let directory = scratch("parts");
        let path = directory.join("bytes");
        let bytes: Vec<u8> = (0..200_000u32).map(|n| (n % 251) as u8).collect();
        File::create(&path)
            .and_then(|mut file| file.write_all(&bytes))
            .expect("a file");
        let parts = vec![(10, 20), (20, 25), (70_000, 199_000), (5, 6), (300, 300)];
        let mut expected = Vec::new();
        for &(start, end) in &parts {
            expected.extend_from_slice(&bytes[start as usize..end as usize]);
        }
        let mut read = Vec::new();
        Ranges::new(File::open(&path).expect("the file"), parts.clone())
            .read_to_end(&mut read)
            .expect("the parts");
        assert_eq!(read, expected);
        // In small steps, and line by line as a buffered reader is used.
        let mut ranges = Ranges::new(File::open(&path).expect("the file"), parts);
        let mut read = Vec::new();
        let mut step = [0; 7];
        loop {
            let n = ranges.read(&mut step).expect("some bytes");
            if n == 0 {
                break;
            }
            read.extend_from_slice(&step[..n]);
        }
        assert_eq!(read, expected);
        // A part that reaches past the end of the file ends with the file.
        let mut read = Vec::new();
        Ranges::new(
            File::open(&path).expect("the file"),
            vec![(199_990, 300_000)],
        )
        .read_to_end(&mut read)
        .expect("the part");
        assert_eq!(read, bytes[199_990..]);
        fs::remove_dir_all(&directory).expect("the directory is removed");
    }

    /// The places that an index gives for a stretch of a sequence are those
    /// that the library gives for it, which finds them in another way: it
    /// goes through all bins of the sequence.
    #[test]
    fn the_bins_of_a_stretch_are_those_that_the_library_finds() {
        use crate::source::{AlignmentFile, RecordSource};
        use noodles::core::region::Interval;

        fn compare<I: reference_sequence::Index>(
            index: &binning_index::Index<I>,
            header: &Header,
        ) -> usize {
            let mut state = 20_261_219u64;
            let mut below = |n: u64| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                (state >> 33) % n
            };
            let mut with_chunks = 0;
            for round in 0..3000 {
                let id = below(3) as usize;
                let length = header.references[id].length;
                // At the border of two bins or anywhere; short or long.
                let start = if round % 2 == 0 {
                    ((below(length >> 14) + 1) << 14) - 3 + below(6)
                } else {
                    below(length)
                }
                .min(length - 1);
                let end =
                    (start + 1 + [0, 1, 2, 50, 20_000, 2_000_000][below(6) as usize]).min(length);
                let region = crate::selection::Region {
                    name: header.references[id].name.clone(),
                    start,
                    end,
                };
                let selection = Selection::new(header, None, Some(&[region])).expect("a selection");
                let mut found = chunks_of(index, header, &selection).expect("chunks");
                found.sort_unstable();
                let mut joined: Vec<(u64, u64)> = Vec::new();
                for (start, end) in found {
                    match joined.last_mut() {
                        Some(last) if start <= last.1 => last.1 = last.1.max(end),
                        _ => joined.push((start, end)),
                    }
                }
                let position =
                    |from_0: u64| Position::new(from_0 as usize + 1).expect("a position");
                let interval = Interval::from(position(start)..=position(end - 1));
                let expected: Vec<(u64, u64)> = index
                    .query(id, interval)
                    .expect("the chunks of the library")
                    .iter()
                    .map(|chunk| (u64::from(chunk.start()), u64::from(chunk.end())))
                    .collect();
                assert_eq!(joined, expected, "sequence {id}, {start} to {end}");
                with_chunks += usize::from(!expected.is_empty());
            }
            with_chunks
        }

        let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/regions");
        let file = AlignmentFile::open(fixtures.join("reads.blocks.bam")).expect("the fixture");
        let bai = bai::fs::read(fixtures.join("reads.blocks.bam.bai")).expect("the index");
        assert!(compare(&bai, file.header()) > 1000);
        let csi = csi::fs::read(fixtures.join("reads.blocks.bam.csi")).expect("the index");
        assert!(compare(&csi, file.header()) > 1000);
    }

    #[test]
    fn an_index_is_looked_for_next_to_the_file() {
        let directory = scratch("find");
        let at = |name: &str| directory.join(name);
        let touch = |name: &str| File::create(at(name)).expect("a file");
        touch("reads.bam");
        assert_eq!(find(&at("reads.bam"), false), None);
        touch("reads.bai");
        assert_eq!(
            find(&at("reads.bam"), false),
            Some((at("reads.bai"), Kind::Bai))
        );
        touch("reads.bam.bai");
        assert_eq!(
            find(&at("reads.bam"), false),
            Some((at("reads.bam.bai"), Kind::Bai))
        );
        touch("reads.csi");
        assert_eq!(
            find(&at("reads.bam"), false),
            Some((at("reads.csi"), Kind::Csi))
        );
        touch("reads.bam.csi");
        assert_eq!(
            find(&at("reads.bam"), false),
            Some((at("reads.bam.csi"), Kind::Csi))
        );
        // The index of a CRAM file is another, and a directory is none.
        assert_eq!(find(&at("reads.cram"), true), None);
        fs::create_dir(at("reads.cram.crai")).expect("a directory");
        touch("reads.crai");
        assert_eq!(
            find(&at("reads.cram"), true),
            Some((at("reads.crai"), Kind::Crai))
        );
        // A file is not its own index.
        touch("other.bai");
        assert_eq!(find(&at("other.bai"), false), None);
        fs::remove_dir_all(&directory).expect("the directory is removed");
    }
}
