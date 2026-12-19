//! The bases and the tags of a BAM record, read from its bytes.
//!
//! The library reads both, one base at a time and every tag with its value,
//! and that took a third of the time of decoding a record
//! (`docs/decisions/0007-speed.md`). What is here gives the same bases and
//! the same three tags; whatever it is not sure of it leaves to the library,
//! so an input that is not as it should be is told as before.

use super::Spare;
use crate::record::Record;

/// The two bases of a byte of a BAM sequence (SAM specification, section 4.2:
/// `=ACMGRSVTWYHKDBN`, the first base in the high four bits).
const BASES: [[u8; 2]; 256] = {
    let letters = *b"=ACMGRSVTWYHKDBN";
    let mut bases = [[0; 2]; 256];
    let mut byte = 0;
    while byte < 256 {
        bases[byte] = [letters[byte >> 4], letters[byte & 15]];
        byte += 1;
    }
    bases
};

/// Appends the `count` bases that `packed` holds. `false`, with nothing
/// appended, if it does not hold exactly that many.
pub(super) fn bases(packed: &[u8], count: usize, out: &mut Vec<u8>) -> bool {
    if packed.len() != count.div_ceil(2) {
        return false;
    }
    let start = out.len();
    out.resize(start + packed.len() * 2, 0);
    let (pairs, _) = out[start..].as_chunks_mut::<2>();
    for (pair, &byte) in pairs.iter_mut().zip(packed) {
        *pair = BASES[usize::from(byte)];
    }
    out.truncate(start + count);
    true
}

/// Reads `MD`, `RG` and `NM` out of the tags of a BAM record and passes over
/// the others.
///
/// `false` if the bytes are not tags from the first to the last; the record
/// is then as it was before the call, and the library is to say what is
/// wrong.
pub(super) fn tags(mut data: &[u8], record: &mut Record, spare: &mut Spare) -> bool {
    let mut md = None;
    let mut read_group = None;
    let mut edit_distance = record.edit_distance;
    while let Some((&[first, second, kind], rest)) = data.split_first_chunk::<3>() {
        let Some((value, rest)) = value(kind, rest) else {
            return false;
        };
        // As the library has it: a tag that comes twice counts the second
        // time, `MD` and `RG` only as strings, and `NM` of another type than
        // a whole number is no edit distance.
        match (&[first, second], kind) {
            (b"MD", b'Z') => md = Some(value),
            (b"RG", b'Z') => read_group = Some(value),
            (b"NM", _) => edit_distance = integer(kind, value).and_then(|n| u32::try_from(n).ok()),
            _ => {}
        }
        data = rest;
    }
    if !data.is_empty() {
        return false;
    }
    if let Some(md) = md {
        record.md = spare.md(md);
    }
    if let Some(read_group) = read_group {
        record.read_group = spare.read_group(read_group);
    }
    record.edit_distance = edit_distance;
    true
}

/// The bytes of a value of type `kind` at the start of `bytes`, and what
/// comes after it. `None` for a type that the format does not have and for a
/// value that the bytes are too few for.
///
/// The types and their sizes are those of the SAM specification, section
/// 4.2.4. A string is given without the zero that ends it, an array with its
/// type and its number of elements.
#[inline]
fn value(kind: u8, bytes: &[u8]) -> Option<(&[u8], &[u8])> {
    let len = match kind {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'Z' | b'H' => {
            let end = bytes.iter().position(|&byte| byte == 0)?;
            return Some((&bytes[..end], &bytes[end + 1..]));
        }
        b'B' => {
            let (&[subtype, a, b, c, d], _) = bytes.split_first_chunk::<5>()?;
            let size = match subtype {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            let count = usize::try_from(u32::from_le_bytes([a, b, c, d])).ok()?;
            count.checked_mul(size)?.checked_add(5)?
        }
        _ => return None,
    };
    bytes.split_at_checked(len)
}

/// The value of a tag of an integer type; `None` for any other type.
fn integer(kind: u8, value: &[u8]) -> Option<i64> {
    Some(match (kind, value) {
        (b'c', &[a]) => i64::from(a as i8),
        (b'C', &[a]) => i64::from(a),
        (b's', &[a, b]) => i64::from(i16::from_le_bytes([a, b])),
        (b'S', &[a, b]) => i64::from(u16::from_le_bytes([a, b])),
        (b'i', &[a, b, c, d]) => i64::from(i32::from_le_bytes([a, b, c, d])),
        (b'I', &[a, b, c, d]) => i64::from(u32::from_le_bytes([a, b, c, d])),
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use noodles::bam;

    use super::*;

    /// A record as the library reads it from the bytes of a BAM file: an
    /// unplaced read named `r` with these bases and tags.
    fn of_the_library(count: usize, packed: &[u8], data: &[u8]) -> bam::Record {
        let mut bytes = Vec::new();
        bytes.extend_from_slice(&(-1i32).to_le_bytes()); // reference sequence
        bytes.extend_from_slice(&(-1i32).to_le_bytes()); // position
        bytes.extend_from_slice(&[2, 0]); // length of the name, mapping quality
        bytes.extend_from_slice(&4680u16.to_le_bytes()); // bin
        bytes.extend_from_slice(&0u16.to_le_bytes()); // CIGAR operations
        bytes.extend_from_slice(&4u16.to_le_bytes()); // flags
        bytes.extend_from_slice(&(count as u32).to_le_bytes());
        bytes.extend_from_slice(&(-1i32).to_le_bytes()); // of the mate
        bytes.extend_from_slice(&(-1i32).to_le_bytes());
        bytes.extend_from_slice(&0i32.to_le_bytes()); // template length
        bytes.extend_from_slice(b"r\0");
        bytes.extend_from_slice(packed);
        bytes.extend(std::iter::repeat_n(30, count));
        bytes.extend_from_slice(data);
        let mut file = (bytes.len() as u32).to_le_bytes().to_vec();
        file.extend_from_slice(&bytes);
        let mut record = bam::Record::default();
        let read = bam::io::Reader::from(&file[..])
            .read_record(&mut record)
            .expect("a record");
        assert_eq!(read, bytes.len());
        record
    }

    /// A small generator of numbers, the same on every run.
    struct Numbers(u64);

    impl Numbers {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    #[test]
    fn bases_are_those_that_the_library_reads() {
        let mut numbers = Numbers(0x9e37_79b9_7f4a_7c15);
        for count in 0..300usize {
            let packed: Vec<u8> = (0..count.div_ceil(2))
                .map(|_| numbers.next() as u8)
                .collect();
            let record = of_the_library(count, &packed, b"");
            let sequence = record.sequence();
            assert_eq!((sequence.as_bytes(), sequence.len()), (&packed[..], count));
            let mut ours = b"kept".to_vec();
            assert!(bases(&packed, count, &mut ours));
            let theirs: Vec<u8> = sequence.iter().collect();
            assert_eq!(&ours[..4], b"kept");
            assert_eq!(&ours[4..], theirs, "{count} bases");
        }
        // Every byte, both of its bases.
        let every: Vec<u8> = (0..=255).collect();
        let mut ours = Vec::new();
        assert!(bases(&every, 512, &mut ours));
        let record = of_the_library(512, &every, b"");
        assert_eq!(ours, record.sequence().iter().collect::<Vec<u8>>());
    }

    #[test]
    fn bytes_that_do_not_hold_the_bases_are_left_to_the_library() {
        let mut out = b"kept".to_vec();
        assert!(!bases(&[0x12], 3, &mut out));
        assert!(!bases(&[0x12, 0x34], 2, &mut out));
        assert_eq!(out, b"kept");
    }

    /// What the library makes of the tags: the three fields, or that it
    /// cannot read them.
    type Read = Option<(Option<Vec<u8>>, Option<Vec<u8>>, Option<u32>)>;

    fn by_the_library(data: &[u8]) -> Read {
        let theirs = of_the_library(0, b"", data);
        assert_eq!(theirs.data().as_bytes(), data);
        let mut record = Record::default();
        for field in theirs.data().iter() {
            crate::source::tag(&mut record, &mut Spare::default(), field).ok()?;
        }
        Some((record.md, record.read_group, record.edit_distance))
    }

    fn by_this(data: &[u8]) -> Read {
        let mut record = Record::default();
        let whole = tags(data, &mut record, &mut Spare::default());
        if !whole {
            assert_eq!(record, Record::default(), "a record was touched");
        }
        whole.then_some((record.md, record.read_group, record.edit_distance))
    }

    /// One tag with a value, well formed.
    fn a_tag(numbers: &mut Numbers, out: &mut Vec<u8>) {
        let names: [&[u8; 2]; 8] = [b"MD", b"RG", b"NM", b"XA", b"AS", b"md", b"NH", b"ZZ"];
        let name = names[numbers.below(8) as usize];
        out.extend_from_slice(name);
        // The three tags that are read mostly have the type they should
        // have, and sometimes any other.
        let kinds: &[u8] = match (name, numbers.below(3)) {
            (b"MD" | b"RG", 1..) => b"Z",
            (b"NM", 1..) => b"cCsSiI",
            _ => b"AcCsSiIfZHB",
        };
        let kind = kinds[numbers.below(kinds.len() as u64) as usize];
        out.push(kind);
        match kind {
            b'A' | b'c' | b'C' => out.push(numbers.next() as u8),
            b's' | b'S' => out.extend_from_slice(&(numbers.next() as u16).to_le_bytes()),
            b'i' | b'I' | b'f' => {
                // Small and large numbers, of either sign.
                let value = match numbers.below(3) {
                    0 => numbers.below(40) as u32,
                    1 => numbers.next() as u32,
                    _ => (numbers.below(40) as i32).wrapping_neg() as u32,
                };
                out.extend_from_slice(&value.to_le_bytes());
            }
            b'Z' | b'H' => {
                for _ in 0..numbers.below(12) {
                    out.push(1 + numbers.below(255) as u8);
                }
                out.push(0);
            }
            _ => {
                let subtypes = b"cCsSiIf";
                let subtype = subtypes[numbers.below(7) as usize];
                let size = match subtype {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                let count = numbers.below(5) as u32;
                out.push(subtype);
                out.extend_from_slice(&count.to_le_bytes());
                for _ in 0..count * size {
                    out.push(numbers.next() as u8);
                }
            }
        }
    }

    #[test]
    fn tags_are_those_that_the_library_reads() {
        let mut numbers = Numbers(0x2545_f491_4f6c_dd1d);
        let (mut read, mut left) = (0, 0);
        let mut seen = [0; 3];
        for _ in 0..20_000 {
            let mut data = Vec::new();
            for _ in 0..numbers.below(7) {
                a_tag(&mut numbers, &mut data);
            }
            // One in three is damaged: cut short, or with a byte changed.
            match numbers.below(6) {
                0 if !data.is_empty() => {
                    let keep = numbers.below(data.len() as u64) as usize;
                    data.truncate(keep);
                }
                1 if !data.is_empty() => {
                    let at = numbers.below(data.len() as u64) as usize;
                    data[at] = numbers.next() as u8;
                }
                _ => {}
            }
            let theirs = by_the_library(&data);
            match by_this(&data) {
                Some(ours) => {
                    read += 1;
                    seen[0] += usize::from(ours.0.is_some());
                    seen[1] += usize::from(ours.1.is_some());
                    seen[2] += usize::from(ours.2.is_some());
                    assert_eq!(Some(ours), theirs, "{data:?}");
                }
                // What is left to the library is what the library refuses.
                None => {
                    left += 1;
                    assert_eq!(theirs, None, "{data:?}");
                }
            }
        }
        assert!(read > 12_000 && left > 2_000, "{read} read, {left} left");
        assert!(seen.iter().all(|&n| n > 1_000), "{seen:?}");
    }

    #[test]
    fn a_tag_that_comes_twice_counts_the_second_time() {
        let data = b"MDZ1\0NMC\x05MDZ22\0NMZx\0RGZa\0";
        assert_eq!(
            by_this(data),
            Some((Some(b"22".to_vec()), Some(b"a".to_vec()), None))
        );
        assert_eq!(by_this(data), by_the_library(data));
        // A negative number is no edit distance, and neither is `MD` as
        // anything but a string.
        let data = b"NMc\xffMDA1";
        assert_eq!(by_this(data), Some((None, None, None)));
        assert_eq!(by_this(data), by_the_library(data));
    }
}
