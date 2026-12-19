//! SAM text with many reads, made up from a fixed sequence of numbers.
//!
//! The fixtures have at most sixty reads, which is one batch. Tests of what
//! happens between batches and between threads need thousands, and those are
//! not worth megabytes in the repository. The reads differ in length, strand,
//! flags, clipping, insertions, deletions and mismatches, so that the order of
//! the input shows in the output of `legacy` (D-19) and every counter is used.

#![allow(
    dead_code,
    reason = "each test file uses a different part of the helpers"
)]

/// A xorshift generator: the same numbers on every machine.
struct Numbers(u64);

impl Numbers {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    /// A number below `bound`.
    fn below(&mut self, bound: u64) -> u64 {
        self.next() % bound
    }
}

/// Names and lengths of the reference sequences in the header.
pub const REFERENCES: [(&str, u64); 2] = [("chrA", 200_000), ("chrB", 50_000)];

/// The header lines.
pub fn header() -> String {
    let mut text = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for (name, length) in REFERENCES {
        text.push_str(&format!("@SQ\tSN:{name}\tLN:{length}\n"));
    }
    text
}

/// The record lines of `reads` reads, without line ends.
pub fn records(reads: usize) -> Vec<String> {
    let mut numbers = Numbers(0x9e37_79b9_7f4a_7c15);
    let mut lines = Vec::with_capacity(reads);
    for index in 0..reads {
        // Forty short lengths, each also 128, 256 and 384 longer, all equally
        // frequent. That makes 160 lengths per strand, for which a Java hash
        // map has 256 slots: a length and the one 256 above it share a slot,
        // and which of the two the map hands out first depends on which it
        // was given first. Without such pairs the order of the reads would
        // not show in any file.
        let length = 20 + numbers.below(40) as usize + 128 * numbers.below(4) as usize;
        let bases: Vec<u8> = (0..length)
            .map(|_| b"ACGT"[numbers.below(4) as usize])
            .collect();
        let (reference, reference_length) = REFERENCES[usize::from(numbers.below(5) == 0)];
        let position = 1 + numbers.below(reference_length - 400);
        let mut flag = if numbers.below(2) == 0 { 0 } else { 16 };
        // Now and then a read that `profile` leaves out.
        flag |= match numbers.below(40) {
            0 => 1024,
            1 => 256,
            2 => 512,
            _ => 0,
        };
        let prefix = if numbers.below(3) == 0 { "M_" } else { "" };

        // A base of the reference that the read does not have at `at`.
        let other = |at: usize| match bases[at] {
            b'A' => 'C',
            b'C' => 'G',
            b'G' => 'T',
            _ => 'A',
        };
        let (cigar, md, distance) = match numbers.below(8) {
            // One mismatch.
            0 | 1 => {
                let at = numbers.below(length as u64) as usize;
                (
                    format!("{length}M"),
                    format!("{at}{}{}", other(at), length - at - 1),
                    1,
                )
            }
            // Two mismatches next to the ends.
            2 => (
                format!("{length}M"),
                format!("0{}{}{}0", other(0), length - 2, other(length - 1)),
                2,
            ),
            // Soft clips at both ends.
            3 => (format!("3S{}M2S", length - 5), (length - 5).to_string(), 0),
            // An inserted base.
            4 => (
                format!("10M1I{}M", length - 11),
                (length - 1).to_string(),
                1,
            ),
            // Two deleted bases.
            5 => (
                format!("10M2D{}M", length - 10),
                format!("10^AC{}", length - 10),
                2,
            ),
            _ => (format!("{length}M"), length.to_string(), 0),
        };
        lines.push(format!(
            "{prefix}read{index}\t{flag}\t{reference}\t{position}\t37\t{cigar}\t*\t0\t0\t{}\t{}\tNM:i:{distance}\tMD:Z:{md}",
            String::from_utf8(bases).expect("letters"),
            "I".repeat(length),
        ));
    }
    lines
}

/// A SAM file of the given record lines.
pub fn sam(records: &[String]) -> String {
    let mut text = header();
    for record in records {
        text.push_str(record);
        text.push('\n');
    }
    text
}

/// The line with one field replaced; fields are counted from 0.
pub fn with_field(line: &str, field: usize, value: &str) -> String {
    let mut fields: Vec<&str> = line.split('\t').collect();
    fields[field] = value;
    fields.join("\t")
}

/// The name of a record line if `profile` counts the read, that is if none of
/// the flags that keep a read out is set.
pub fn counted_name(line: &str) -> Option<&str> {
    let mut fields = line.split('\t');
    let name = fields.next()?;
    let flag: u16 = fields.next()?.parse().ok()?;
    (flag & (4 | 256 | 512 | 1024 | 2048) == 0).then_some(name)
}
