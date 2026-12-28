//! The optional fields of a record, whole.
//!
//! The engine reads three of them ([`Record`](crate::record::Record)); a
//! program that writes records back has to keep them all, in their order and
//! with their types. They are held as BAM stores them.

use std::io;

use noodles::sam::alignment::record::data::field::Value;
use noodles::sam::alignment::record::data::field::value::Array;

/// Optional fields in the order of the record, as a BAM file stores them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Tags(Vec<u8>);

fn damaged() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "its optional fields are damaged",
    )
}

/// How many bytes a number of an array or a field takes.
const fn width(kind: u8) -> Option<usize> {
    Some(match kind {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        _ => return None,
    })
}

/// Bytes of the first field: two of the name, one of the type, the value.
fn first(bytes: &[u8]) -> Option<usize> {
    let kind = *bytes.get(2)?;
    let len = match kind {
        b'Z' | b'H' => 4 + bytes[3..].iter().position(|&byte| byte == 0)?,
        b'B' => {
            let count = u32::from_le_bytes(bytes.get(4..8)?.try_into().ok()?);
            8 + usize::try_from(count).ok()?.checked_mul(width(bytes[3])?)?
        }
        kind => 3 + width(kind)?,
    };
    (len <= bytes.len()).then_some(len)
}

impl Tags {
    /// The fields as a BAM file stores them.
    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    /// Takes the fields away.
    pub fn clear(&mut self) {
        self.0.clear();
    }

    /// Replaces the fields with those of a BAM record.
    pub(crate) fn copy_from(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.0.clear();
        let mut rest = bytes;
        while !rest.is_empty() {
            rest = &rest[first(rest).ok_or_else(damaged)?..];
        }
        self.0.extend_from_slice(bytes);
        Ok(())
    }

    /// Each field: its name, its type, and the bytes of its value. A text
    /// ends with a zero.
    pub fn iter(&self) -> impl Iterator<Item = ([u8; 2], u8, &[u8])> {
        let mut rest = self.0.as_slice();
        std::iter::from_fn(move || {
            let len = first(rest)?;
            let (field, after) = rest.split_at(len);
            rest = after;
            Some(([field[0], field[1]], field[2], &field[3..]))
        })
    }

    /// Whether there is a field of this name.
    pub fn has(&self, name: [u8; 2]) -> bool {
        self.iter().any(|(other, ..)| other == name)
    }

    /// Takes a field away, wherever it is.
    pub fn remove(&mut self, name: [u8; 2]) {
        let mut at = 0;
        while let Some(len) = first(&self.0[at..]) {
            if self.0[at..at + 2] == name {
                self.0.drain(at..at + len);
            } else {
                at += len;
            }
        }
    }

    /// Sets a field to a text, at the end. A field of the name goes away.
    ///
    /// # Panics
    ///
    /// If the text has a zero byte in it, which would end it early.
    pub fn set_text(&mut self, name: [u8; 2], text: &[u8]) {
        assert!(!text.contains(&0), "a zero byte in a text");
        self.remove(name);
        self.head(name, b'Z');
        self.0.extend_from_slice(text);
        self.0.push(0);
    }

    /// Sets a field to a number, at the end. A field of the name goes away.
    pub fn set_float(&mut self, name: [u8; 2], value: f32) {
        self.remove(name);
        self.head(name, b'f');
        self.0.extend_from_slice(&value.to_le_bytes());
    }

    /// Sets a field to a whole number, at the end. A field of the name goes
    /// away.
    ///
    /// # Panics
    ///
    /// If the number does not fit 32 bits, signed or not.
    pub fn set_integer(&mut self, name: [u8; 2], value: i64) {
        self.remove(name);
        assert!(self.integer(name, value), "{value} does not fit");
    }

    fn head(&mut self, name: [u8; 2], kind: u8) {
        self.0.extend_from_slice(&[name[0], name[1], kind]);
    }

    /// Adds a whole number in the smallest type that holds it, unsigned if it
    /// is not negative, as htslib does for the numbers of SAM text.
    fn integer(&mut self, name: [u8; 2], value: i64) -> bool {
        let bytes = value.to_le_bytes();
        let (kind, len) = match value {
            0..=0xff => (b'C', 1),
            0x100..=0xffff => (b'S', 2),
            0x1_0000..=0xffff_ffff => (b'I', 4),
            -0x80..0 => (b'c', 1),
            -0x8000..-0x80 => (b's', 2),
            -0x8000_0000..-0x8000 => (b'i', 4),
            _ => return false,
        };
        self.head(name, kind);
        self.0.extend_from_slice(&bytes[..len]);
        true
    }

    /// Adds a field as the library gives it.
    pub(crate) fn push(&mut self, name: [u8; 2], value: &Value<'_>) -> io::Result<()> {
        if let Some(value) = value.as_int() {
            return if self.integer(name, value) {
                Ok(())
            } else {
                Err(damaged())
            };
        }
        match value {
            Value::Character(value) => {
                self.head(name, b'A');
                self.0.push(*value);
            }
            Value::Float(value) => {
                self.head(name, b'f');
                self.0.extend_from_slice(&value.to_le_bytes());
            }
            Value::String(text) | Value::Hex(text) => {
                let hex = matches!(value, Value::Hex(_));
                self.head(name, if hex { b'H' } else { b'Z' });
                self.0.extend_from_slice(text);
                self.0.push(0);
            }
            Value::Array(array) => {
                self.head(name, b'B');
                macro_rules! numbers {
                    ($kind:literal, $values:expr) => {{
                        self.0.push($kind);
                        let at = self.0.len();
                        self.0.extend_from_slice(&[0; 4]);
                        let mut count = 0_u32;
                        for value in $values.iter() {
                            self.0.extend_from_slice(&value?.to_le_bytes());
                            count += 1;
                        }
                        self.0[at..at + 4].copy_from_slice(&count.to_le_bytes());
                    }};
                }
                match array {
                    Array::Int8(values) => numbers!(b'c', values),
                    Array::UInt8(values) => numbers!(b'C', values),
                    Array::Int16(values) => numbers!(b's', values),
                    Array::UInt16(values) => numbers!(b'S', values),
                    Array::Int32(values) => numbers!(b'i', values),
                    Array::UInt32(values) => numbers!(b'I', values),
                    Array::Float(values) => numbers!(b'f', values),
                }
            }
            _ => unreachable!("whole numbers are dealt with above"),
        }
        Ok(())
    }

    /// Adds the fields to a line of SAM text, each after a tab.
    pub(crate) fn write_sam(&self, line: &mut Vec<u8>) {
        for (name, kind, value) in self.iter() {
            line.push(b'\t');
            line.extend_from_slice(&name);
            line.push(b':');
            match kind {
                b'Z' | b'H' => {
                    line.extend_from_slice(&[kind, b':']);
                    line.extend_from_slice(&value[..value.len() - 1]);
                }
                b'A' => line.extend_from_slice(&[b'A', b':', value[0]]),
                b'B' => {
                    line.extend_from_slice(&[b'B', b':', value[0]]);
                    for number in value[5..].chunks(width(value[0]).expect("a checked field")) {
                        line.push(b',');
                        write_number(value[0], number, line);
                    }
                }
                b'f' | b'd' => {
                    line.extend_from_slice(&[kind, b':']);
                    write_number(kind, value, line);
                }
                _ => {
                    line.extend_from_slice(b"i:");
                    write_number(kind, value, line);
                }
            }
        }
    }
}

/// Adds a number of one of the types of BAM as text.
fn write_number(kind: u8, bytes: &[u8], line: &mut Vec<u8>) {
    let unsigned = || {
        bytes
            .iter()
            .rev()
            .fold(0_i64, |value, &byte| value << 8 | i64::from(byte))
    };
    let signed = || {
        let unused = 64 - 8 * bytes.len() as u32;
        unsigned() << unused >> unused
    };
    let text = match kind {
        b'c' | b's' | b'i' => signed().to_string(),
        b'C' | b'S' | b'I' => unsigned().to_string(),
        b'f' => {
            let value = f32::from_le_bytes(bytes.try_into().expect("four bytes"));
            general(f64::from(value))
        }
        _ => general(f64::from_le_bytes(bytes.try_into().expect("eight bytes"))),
    };
    line.extend_from_slice(text.as_bytes());
}

/// A number as `%g` of C prints it, with six significant digits, which is
/// what samtools does.
fn general(value: f64) -> String {
    if value.is_nan() {
        return "nan".to_owned();
    }
    if value.is_infinite() {
        return if value > 0.0 { "inf" } else { "-inf" }.to_owned();
    }
    let scientific = format!("{value:.5e}");
    let (digits, exponent) = scientific.split_once('e').expect("an exponent");
    let exponent: i32 = exponent.parse().expect("a number");
    let trimmed = |text: &str| {
        if text.contains('.') {
            text.trim_end_matches('0').trim_end_matches('.').to_owned()
        } else {
            text.to_owned()
        }
    };
    if (-4..6).contains(&exponent) {
        let decimals = usize::try_from(5 - exponent).expect("not negative");
        trimmed(&format!("{value:.decimals$}"))
    } else {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trimmed(digits), exponent.abs())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sam(tags: &Tags) -> String {
        let mut line = Vec::new();
        tags.write_sam(&mut line);
        String::from_utf8(line).unwrap()
    }

    #[test]
    fn a_field_is_set_replaced_and_removed() {
        let mut tags = Tags::default();
        tags.set_text(*b"RG", b"one");
        tags.set_integer(*b"NM", 300);
        tags.set_float(*b"MR", 0.25);
        assert_eq!(sam(&tags), "\tRG:Z:one\tNM:i:300\tMR:f:0.25");
        tags.set_text(*b"RG", b"");
        assert_eq!(sam(&tags), "\tNM:i:300\tMR:f:0.25\tRG:Z:");
        tags.remove(*b"MR");
        tags.remove(*b"XX");
        assert!(tags.has(*b"NM") && !tags.has(*b"MR"));
        assert_eq!(sam(&tags), "\tNM:i:300\tRG:Z:");
        // A damaged file may have a field twice.
        tags.copy_from(b"XACaXBCbXACc").unwrap();
        tags.remove(*b"XA");
        assert_eq!(sam(&tags), "\tXB:i:98");
    }

    #[test]
    fn whole_numbers_take_the_smallest_type() {
        for (value, kind) in [
            (0, b'C'),
            (255, b'C'),
            (256, b'S'),
            (65_535, b'S'),
            (65_536, b'I'),
            (4_294_967_295, b'I'),
            (-1, b'c'),
            (-128, b'c'),
            (-129, b's'),
            (-32_768, b's'),
            (-32_769, b'i'),
            (-2_147_483_648, b'i'),
        ] {
            let mut tags = Tags::default();
            tags.set_integer(*b"XN", value);
            assert_eq!(tags.iter().next().unwrap().1, kind, "{value}");
            assert_eq!(sam(&tags), format!("\tXN:i:{value}"));
        }
    }

    /// What `printf("%g")` of C gives.
    #[test]
    fn numbers_are_printed_as_samtools_prints_them() {
        for (value, text) in [
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (0.1, "0.1"),
            (100_000.0, "100000"),
            (999_999.0, "999999"),
            (1_000_000.0, "1e+06"),
            (0.0001, "0.0001"),
            (0.000_012_345_678, "1.23457e-05"),
            (-2.345_678_9, "-2.34568"),
            (999_999.9, "1e+06"),
            (1.5e-30, "1.5e-30"),
            (f64::NEG_INFINITY, "-inf"),
        ] {
            assert_eq!(general(value), text);
        }
    }

    #[test]
    fn damaged_fields_are_an_error() {
        let mut tags = Tags::default();
        for bytes in [
            &b"X"[..],
            b"XAi\x01\x00",
            b"XAZabc",
            b"XA?a",
            b"XABi\xff\xff\xff\xff",
            b"XABz\x00\x00\x00\x00",
        ] {
            assert!(tags.copy_from(bytes).is_err(), "{bytes:?}");
            assert!(tags.as_bytes().is_empty());
        }
        tags.copy_from(b"XABs\x02\x00\x00\x00\x01\x00\xff\xffXBAq")
            .unwrap();
        assert_eq!(sam(&tags), "\tXA:B:s,1,-1\tXB:A:q");
    }
}
