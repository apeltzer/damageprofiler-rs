//! What the bytes of a container say that the library does not pass on.
//!
//! The positions of the reads in a slice are stored as they are, or each as
//! its distance from the one before, and the first as its distance from the
//! start that the header of the slice gives. A slice with reads of several
//! sequences has no start, and the specification has 0 written there. Old
//! versions of htsjdk wrote -1 and counted from it: Picard 2.18.9 and
//! cramtools 3.0 do, Picard 2.27.4 does not. samtools 1.10 counts from what
//! the field says and reads these files as they were meant; samtools 1.16.1
//! and 1.25 refuse them. The library counts
//! from 0 whatever the field says, and so has every read of such a slice one
//! position to the right of where it is, with the bases that it finds there.
//!
//! So the field is read here ([`starts`]), from a copy of the bytes that the
//! library read ([`Copied`]).

use std::io::{self, BufRead, Read};

/// Passes on what is read from an input, and keeps a copy of it while it is
/// told to.
pub(in crate::source) struct Copied<R> {
    input: R,
    copy: Option<Vec<u8>>,
}

impl<R> Copied<R> {
    pub(in crate::source) fn new(input: R) -> Self {
        Self { input, copy: None }
    }

    /// The input itself. What is read from it directly is not copied.
    pub(super) fn input(&mut self) -> &mut R {
        &mut self.input
    }

    /// Begins a copy.
    pub(in crate::source) fn copy(&mut self) {
        self.copy = Some(Vec::new());
    }

    /// Ends the copy and hands it over.
    pub(in crate::source) fn copied(&mut self) -> Vec<u8> {
        self.copy.take().unwrap_or_default()
    }
}

impl<R: BufRead> Read for Copied<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let read = self.input.read(buffer)?;
        if let Some(copy) = &mut self.copy {
            copy.extend_from_slice(&buffer[..read]);
        }
        Ok(read)
    }
}

/// Where the positions of a slice count from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Start {
    /// From where the library has them count, or the positions are stored as
    /// they are.
    Usual,
    /// From one position before that.
    OneBefore,
    /// From this position in a slice with reads of several sequences, which
    /// nothing is known to write.
    Other(i32),
}

/// Where the positions of each slice of a container count from. `blocks` are
/// the bytes of the container after its header, and `landmarks` where the
/// slices begin in them.
///
/// A slice whose header cannot be read here, because it is compressed or cut
/// short, counts as usual: the library says what is wrong with it, if
/// something is.
pub(super) fn starts(blocks: &[u8], landmarks: &[usize]) -> Vec<Start> {
    let differences = positions_are_differences(blocks);
    landmarks
        .iter()
        .map(|&landmark| {
            let header = blocks.get(landmark..).and_then(slice_header);
            match (header, differences) {
                (Some((MANY, -1)), Some(true)) => Start::OneBefore,
                (Some((MANY, 0)), _) | (Some((MANY, _)), Some(false)) => Start::Usual,
                (Some((MANY, start)), _) => Start::Other(start),
                _ => Start::Usual,
            }
        })
        .collect()
}

/// What stands for the sequence of a slice that has reads of several.
const MANY: i32 = -2;

/// The content types of the blocks that are looked at.
const COMPRESSION_HEADER: u8 = 1;
const SLICE_HEADER: u8 = 2;

/// Bytes that are read from the front.
struct Bytes<'a>(&'a [u8]);

impl<'a> Bytes<'a> {
    fn take(&mut self, len: usize) -> Option<&'a [u8]> {
        let (taken, rest) = self.0.split_at_checked(len)?;
        self.0 = rest;
        Some(taken)
    }

    fn byte(&mut self) -> Option<u8> {
        self.take(1).map(|byte| byte[0])
    }

    /// A number of 32 bits in one to five bytes: the leading bits of the
    /// first byte that are set say how many bytes follow it.
    fn itf8(&mut self) -> Option<i32> {
        let first = self.byte()?;
        let more = (first.leading_ones() as usize).min(4);
        let rest = self.take(more)?;
        let mut value = u32::from(first) & (0xff >> (more + 1).min(4));
        for (index, &byte) in rest.iter().enumerate() {
            // The fifth byte gives four bits only.
            value = if index == 3 {
                value << 4 | u32::from(byte & 0x0f)
            } else {
                value << 8 | u32::from(byte)
            };
        }
        Some(value.cast_signed())
    }

    /// The content of a block of the given type that is stored as it is.
    fn block(&mut self, content_type: u8) -> Option<Bytes<'a>> {
        const AS_IT_IS: u8 = 0;
        let method = self.byte()?;
        let found = self.byte()?;
        let _id = self.itf8()?;
        let size = usize::try_from(self.itf8()?).ok()?;
        let _unpacked = self.itf8()?;
        let content = self.take(size)?;
        (method == AS_IT_IS && found == content_type).then_some(Bytes(content))
    }
}

/// The sequence and the start that the header of a slice gives.
fn slice_header(bytes: &[u8]) -> Option<(i32, i32)> {
    let mut header = Bytes(bytes).block(SLICE_HEADER)?;
    Some((header.itf8()?, header.itf8()?))
}

/// Whether the positions in the slices of a container are stored as
/// distances, which the first block of the container says. `None` if that
/// cannot be read here.
fn positions_are_differences(blocks: &[u8]) -> Option<bool> {
    let mut header = Bytes(blocks).block(COMPRESSION_HEADER)?;
    let size = usize::try_from(header.itf8()?).ok()?;
    let mut map = Bytes(header.take(size)?);
    let entries = map.itf8()?;
    for _ in 0..entries {
        match map.take(2)? {
            b"AP" => return Some(map.byte()? != 0),
            b"RN" | b"RR" => {
                map.byte()?;
            }
            b"SM" => {
                map.take(5)?;
            }
            b"TD" => {
                let size = usize::try_from(map.itf8()?).ok()?;
                map.take(size)?;
            }
            _ => return None,
        }
    }
    // They are, where nothing is said.
    Some(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_of_one_to_five_bytes() {
        // The values that the specification of the format gives for the
        // boundaries of each length, and the two that matter here.
        for (bytes, value) in [
            (&[0x00][..], 0),
            (&[0x7f], 127),
            (&[0x80, 0x80], 128),
            (&[0xbf, 0xff], 16_383),
            (&[0xc0, 0x40, 0x00], 16_384),
            (&[0xdf, 0xff, 0xff], 2_097_151),
            (&[0xe0, 0x20, 0x00, 0x00], 2_097_152),
            (&[0xef, 0xff, 0xff, 0xff], 268_435_455),
            (&[0xf1, 0x00, 0x00, 0x00, 0x00], 268_435_456),
            (&[0xf7, 0xff, 0xff, 0xff, 0x0f], i32::MAX),
            (&[0xff, 0xff, 0xff, 0xff, 0x0f], -1),
            (&[0xff, 0xff, 0xff, 0xff, 0x0e], -2),
            // Of the fifth byte only the lower half counts. htsjdk sets the
            // upper half in a negative number.
            (&[0xff, 0xff, 0xff, 0xff, 0xfe], -2),
            (&[0xf0, 0x00, 0x00, 0x00, 0xf5], 5),
        ] {
            let mut input = Bytes(bytes);
            assert_eq!(input.itf8(), Some(value), "{bytes:02x?}");
            assert!(input.0.is_empty(), "{bytes:02x?}");
        }
        assert_eq!(Bytes(&[]).itf8(), None);
        assert_eq!(Bytes(&[0xff, 0xff]).itf8(), None);
    }

    /// A block that is stored as it is, without the checksum after it.
    fn block(content_type: u8, content: &[u8]) -> Vec<u8> {
        let size = u8::try_from(content.len()).expect("a short block");
        assert!(size < 0x80);
        let mut block = vec![0, content_type, 0, size, size];
        block.extend_from_slice(content);
        block
    }

    const MINUS_1: [u8; 5] = [0xff, 0xff, 0xff, 0xff, 0x0f];
    const MINUS_2: [u8; 5] = [0xff, 0xff, 0xff, 0xff, 0x0e];

    fn container(map: &[u8], slices: &[&[u8]]) -> (Vec<u8>, Vec<usize>) {
        let mut blocks = block(COMPRESSION_HEADER, map);
        blocks.extend_from_slice(&[0; 4]);
        let mut landmarks = Vec::new();
        for slice in slices {
            landmarks.push(blocks.len());
            blocks.extend(block(SLICE_HEADER, slice));
            blocks.extend_from_slice(&[0; 4]);
        }
        (blocks, landmarks)
    }

    #[test]
    fn where_the_positions_of_a_slice_count_from() {
        // The map: the number of bytes that follow, the number of its
        // entries, the entries.
        let map = |entries: &[&[u8]]| {
            let entries_len = u8::try_from(entries.len()).expect("few entries");
            let content = entries.concat();
            let size = u8::try_from(content.len() + 1).expect("a short map");
            [&[size, entries_len][..], &content].concat()
        };
        let differences = map(&[b"RN\x01", b"SM\x00\x00\x00\x00\x00", b"AP\x01"]);
        let as_they_are = map(&[b"RN\x01", b"TD\x02\x00\x00", b"AP\x00"]);
        let nothing_said = map(&[b"RR\x01"]);
        let unknown = map(&[b"XX\x01"]);
        let many_from = |start: &[u8]| [&MINUS_2[..], start, &[0]].concat();
        let slices = [
            many_from(&MINUS_1),
            many_from(&[0]),
            many_from(&[7]),
            // One sequence, the first, from position 7.
            vec![0, 7, 30],
            [&MINUS_1[..], &MINUS_1, &[0]].concat(),
        ];
        let slices: Vec<&[u8]> = slices.iter().map(Vec::as_slice).collect();
        use Start::{OneBefore, Other, Usual};
        for (map, expected) in [
            (&differences, [OneBefore, Usual, Other(7), Usual, Usual]),
            (&nothing_said, [OneBefore, Usual, Other(7), Usual, Usual]),
            (&as_they_are, [Usual; 5]),
            (&unknown, [Other(-1), Usual, Other(7), Usual, Usual]),
        ] {
            let (blocks, landmarks) = container(map, &slices);
            assert_eq!(starts(&blocks, &landmarks), expected, "{map:02x?}");
        }
        // A slice that is not there, or not whole, or compressed.
        let (mut blocks, landmarks) = container(&differences, &slices[..1]);
        assert_eq!(starts(&blocks, &[blocks.len() + 1]), [Usual]);
        assert_eq!(starts(&blocks[..landmarks[0] + 7], &landmarks), [Usual]);
        blocks[landmarks[0]] = 1;
        assert_eq!(starts(&blocks, &landmarks), [Usual]);
    }

    #[test]
    fn a_copy_is_kept_while_it_is_asked_for() {
        let mut input = Copied::new(&b"abcdefgh"[..]);
        let mut two = [0; 2];
        input.read_exact(&mut two).unwrap();
        input.copy();
        input.read_exact(&mut two).unwrap();
        input.read_exact(&mut two).unwrap();
        assert_eq!(input.copied(), b"cdef");
        input.read_exact(&mut two).unwrap();
        assert_eq!(&two, b"gh");
        assert_eq!(input.copied(), b"");
    }
}
