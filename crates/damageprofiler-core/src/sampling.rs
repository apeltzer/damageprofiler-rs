//! Fewer reads than the input has: a random share of them, the first so many,
//! or both.
//!
//! # A share of the reads
//!
//! [`Subsample`] decides for every record whether it is looked at, from its
//! name and a seed alone: the name is hashed with SipHash-2-4 under the key
//! `(seed, 0)`, and the record is kept if the upper 53 bits of the hash, read
//! as a number, are below the fraction times 2^53. Nothing else enters into
//! it, so
//!
//! * the same reads are kept for any number of threads, in any order of the
//!   records, from SAM, BAM or CRAM, on any platform and in any version of
//!   this tool that follows this rule. (A CRAM file can be written without
//!   the names of its reads. Its reads then have other names than they had,
//!   and other reads are kept.)
//! * records of one name are kept or left out together: the two reads of a
//!   pair, and the secondary and supplementary alignments of a read;
//! * with one seed, the reads of a smaller fraction are among those of a
//!   larger one.
//!
//! The price is that the name stands for the read. Records without a name
//! (`*`) are all kept or all left out, and reads of different libraries that
//! happen to have the same name share their fate. The share of the reads
//! that is kept is the fraction only on average: every name is a draw of its
//! own.
//!
//! SipHash is a keyed hash whose output cannot be told from random numbers
//! without the key, so the structure that read names have (flow cell, lane,
//! tile, coordinates) does not show in which reads are kept. The
//! implementation here is checked against the values of the SipHash paper.
//!
//! # The first so many
//!
//! [`Sampling::max_reads`] is passed on to [`crate::pool::run_up_to`], which
//! says how a run stops at exactly that read for any number of threads.

use std::num::NonZero;

/// Why a fraction is not one of reads to keep.
#[derive(Clone, Copy, Debug, PartialEq, thiserror::Error)]
#[error("{0} is not a fraction of the reads: it has to be above 0 and at most 1")]
pub struct NotAFraction(pub f64);

/// A random share of the reads, chosen by their names.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Subsample {
    fraction: f64,
    seed: u64,
    /// A name is kept if the upper 53 bits of its hash are below this.
    below: u64,
}

/// Bits of a hash that are compared with the fraction: as many as a `f64`
/// holds exactly.
const BITS: u32 = 53;

impl Subsample {
    /// The share `fraction` of the reads, chosen with `seed`.
    ///
    /// # Errors
    ///
    /// If `fraction` is not above 0 and at most 1.
    pub fn new(fraction: f64, seed: u64) -> Result<Self, NotAFraction> {
        if !(fraction > 0.0 && fraction <= 1.0) {
            return Err(NotAFraction(fraction));
        }
        // Exact: a product with a power of two, and a whole number of at most
        // 54 bits after rounding up.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let below = (fraction * (1u64 << BITS) as f64).ceil() as u64;
        Ok(Self {
            fraction,
            seed,
            below,
        })
    }

    /// The share of the reads that is kept, on average.
    pub const fn fraction(&self) -> f64 {
        self.fraction
    }

    /// The seed of the choice.
    pub const fn seed(&self) -> u64 {
        self.seed
    }

    /// Whether records of this name are kept.
    pub fn keeps(&self, name: &[u8]) -> bool {
        siphash_2_4(self.seed, 0, name) >> (u64::BITS - BITS) < self.below
    }
}

/// Which reads of the input are counted.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sampling {
    /// Only a random share of the records is looked at.
    pub subsample: Option<Subsample>,
    /// Counting stops with the read that makes this many.
    pub max_reads: Option<NonZero<u64>>,
}

impl Sampling {
    /// Every read.
    pub const ALL: Self = Self {
        subsample: None,
        max_reads: None,
    };
}

/// SipHash-2-4 of `data` under the key `(k0, k1)`, as Aumasson and Bernstein
/// define it ("SipHash: a fast short-input PRF", 2012).
fn siphash_2_4(k0: u64, k1: u64, data: &[u8]) -> u64 {
    fn round(v: &mut [u64; 4]) {
        v[0] = v[0].wrapping_add(v[1]);
        v[1] = v[1].rotate_left(13) ^ v[0];
        v[0] = v[0].rotate_left(32);
        v[2] = v[2].wrapping_add(v[3]);
        v[3] = v[3].rotate_left(16) ^ v[2];
        v[0] = v[0].wrapping_add(v[3]);
        v[3] = v[3].rotate_left(21) ^ v[0];
        v[2] = v[2].wrapping_add(v[1]);
        v[1] = v[1].rotate_left(17) ^ v[2];
        v[2] = v[2].rotate_left(32);
    }
    fn word(bytes: &[u8]) -> u64 {
        bytes
            .iter()
            .rev()
            .fold(0, |word, &byte| word << 8 | u64::from(byte))
    }
    let mut v = [
        k0 ^ 0x736f_6d65_7073_6575,
        k1 ^ 0x646f_7261_6e64_6f6d,
        k0 ^ 0x6c79_6765_6e65_7261,
        k1 ^ 0x7465_6462_7974_6573,
    ];
    let mut absorb = |m: u64| {
        v[3] ^= m;
        round(&mut v);
        round(&mut v);
        v[0] ^= m;
    };
    let (words, rest) = data.as_chunks::<8>();
    for bytes in words {
        absorb(u64::from_le_bytes(*bytes));
    }
    // The last word has the bytes that are left and, at its top, the length.
    absorb(word(rest) | (data.len() as u64) << 56);
    v[2] ^= 0xff;
    for _ in 0..4 {
        round(&mut v);
    }
    v[0] ^ v[1] ^ v[2] ^ v[3]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Read names as a sequencer writes them: all alike but for the numbers at
    /// the end.
    fn names(count: u32) -> impl Iterator<Item = Vec<u8>> {
        (0..count).map(|number| {
            format!(
                "A00123:45:HXXXXDSXY:2:{}:{}:{}",
                1101 + number / 40_000,
                1000 + number % 200,
                1000 + number / 200 % 200
            )
            .into_bytes()
        })
    }

    /// The example of the SipHash paper (appendix A), and the first values of
    /// the list that comes with its reference implementation: the key is the
    /// bytes 0 to 15, the message the bytes 0 to n - 1.
    #[test]
    fn the_hash_is_siphash_2_4() {
        let key = (0x0706_0504_0302_0100, 0x0f0e_0d0c_0b0a_0908);
        let message: Vec<u8> = (0..64).collect();
        let hash = |length: usize| siphash_2_4(key.0, key.1, &message[..length]);
        assert_eq!(hash(15), 0xa129_ca61_49be_45e5);
        assert_eq!(hash(0), 0x726f_db47_dd0e_0e31);
        assert_eq!(hash(1), 0x74f8_39c5_93dc_67fd);
        assert_eq!(hash(2), 0x0d6c_8009_d9a9_4f5a);
        assert_eq!(hash(8), 0x93f5_f579_9a93_2462);
    }

    #[test]
    fn a_fraction_is_above_zero_and_at_most_one() {
        for bad in [0.0, -0.0, -0.5, 1.000_000_1, 2.0, f64::NAN, f64::INFINITY] {
            assert!(Subsample::new(bad, 0).is_err(), "{bad}");
        }
        for good in [f64::MIN_POSITIVE, 1e-9, 0.5, 1.0] {
            assert!(Subsample::new(good, 0).is_ok(), "{good}");
        }
    }

    #[test]
    fn all_reads_are_kept_at_one_and_about_the_fraction_below() {
        let count = 200_000u32;
        let all = Subsample::new(1.0, 7).expect("a fraction");
        assert!(names(count).all(|name| all.keeps(&name)));
        for (fraction, seed) in [(0.5, 0), (0.1, 0), (0.1, 1), (0.01, 42), (0.9, u64::MAX)] {
            let subsample = Subsample::new(fraction, seed).expect("a fraction");
            let kept = names(count).filter(|name| subsample.keeps(name)).count() as f64;
            // Five standard deviations of a binomial count: one run in more
            // than a million is outside by chance, and these runs are fixed.
            let expected = f64::from(count) * fraction;
            let deviation = (expected * (1.0 - fraction)).sqrt();
            assert!(
                (kept - expected).abs() < 5.0 * deviation,
                "{fraction} with seed {seed}: {kept} of {count}"
            );
        }
    }

    #[test]
    fn the_reads_of_a_smaller_fraction_are_among_those_of_a_larger_one() {
        let small = Subsample::new(0.05, 3).expect("a fraction");
        let large = Subsample::new(0.3, 3).expect("a fraction");
        let mut kept = 0;
        for name in names(50_000) {
            if small.keeps(&name) {
                kept += 1;
                assert!(large.keeps(&name));
            }
        }
        assert!(kept > 0);
    }

    #[test]
    fn another_seed_keeps_other_reads() {
        let one = Subsample::new(0.5, 1).expect("a fraction");
        let two = Subsample::new(0.5, 2).expect("a fraction");
        let count = 50_000u32;
        let both = names(count)
            .filter(|name| one.keeps(name) && two.keeps(name))
            .count() as f64;
        // Independent choices agree on a quarter of the reads.
        let expected = f64::from(count) * 0.25;
        let deviation = (expected * 0.75).sqrt();
        assert!((both - expected).abs() < 5.0 * deviation, "{both}");
    }

    /// The rule itself: the upper 53 bits of the hash, as a number, against
    /// the fraction times 2^53. A read whose number is `n` is left out at the
    /// fraction n / 2^53 and kept at any fraction above it, also one that is
    /// less than (n + 1) / 2^53.
    #[test]
    fn a_read_is_kept_if_its_hash_is_below_the_fraction() {
        let scale = (1u64 << 53) as f64;
        let mut tried = 0;
        for name in names(1_000) {
            let number = siphash_2_4(9, 0, &name) >> 11;
            // Below 2^52, so that a half more is a number a `f64` can hold.
            if number == 0 || number >= 1 << 52 {
                continue;
            }
            tried += 1;
            let at = |fraction: f64| Subsample::new(fraction, 9).expect("a fraction");
            assert!(!at(number as f64 / scale).keeps(&name));
            assert!(!at((number as f64 - 0.5) / scale).keeps(&name));
            assert!(at((number as f64 + 0.5) / scale).keeps(&name));
            assert!(at((number as f64 + 1.0) / scale).keeps(&name));
        }
        assert!(tried > 300, "{tried}");
    }
}
