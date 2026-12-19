//! Number formatting against what the Java runtime printed.
//!
//! `tests/golden/java11/number-formatting/expected/formatted.tsv` was written by
//! `tests/fixtures/java/Format.java` inside the container DamageProfiler 1.1 runs
//! in (OpenJDK 11.0.9.1). Each line has the bit pattern of a double and what
//! `Double.toString`, `String.format("%.6f")` and
//! `BigDecimal.valueOf().toPlainString()` make of it.
//!
//! A larger file of the same shape can be compared with
//!
//! ```text
//! JAVA_FORMAT_SWEEP=/path/to/formatted.tsv \
//!     cargo test -p damageprofiler-core --test java_format_against_java -- --ignored
//! ```

mod common;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use damageprofiler_core::java_format::{double_to_string, format_6f, plain_string};

/// What differs from the Java output in a file: counts per column, the first few
/// lines in full, and the binary exponents of the values concerned.
#[derive(Default)]
struct Differences {
    lines: usize,
    to_string: usize,
    six: usize,
    plain: usize,
    examples: Vec<String>,
    binary_exponents: BTreeMap<i32, usize>,
}

impl Differences {
    fn none(&self) -> bool {
        self.to_string + self.six + self.plain == 0
    }

    fn report(&self) -> String {
        format!(
            "{} lines; different: Double.toString {}, %.6f {}, toPlainString {}\n\
             binary exponents: {:?}\n{}",
            self.lines,
            self.to_string,
            self.six,
            self.plain,
            self.binary_exponents,
            self.examples.join("\n")
        )
    }
}

/// 2 to the power of `exponent`, exactly.
fn two_to(exponent: u32) -> f64 {
    (1u128 << exponent) as f64
}

fn compare(path: &Path) -> Differences {
    let file = File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut differences = Differences::default();
    for line in BufReader::new(file).lines() {
        let line = line.expect("readable line");
        let fields: Vec<&str> = line.split('\t').collect();
        assert_eq!(fields.len(), 4, "{line}");
        let bits = u64::from_str_radix(fields[0], 16).expect("bit pattern");
        let value = f64::from_bits(bits);
        let java_plain = (fields[3] != "!").then_some(fields[3]);

        let (to_string, six, plain) = (
            double_to_string(value),
            format_6f(value),
            plain_string(value),
        );
        let wrong = [
            to_string != fields[1],
            six != fields[2],
            plain.as_deref() != java_plain,
        ];
        differences.lines += 1;
        differences.to_string += usize::from(wrong[0]);
        differences.six += usize::from(wrong[1]);
        differences.plain += usize::from(wrong[2]);
        if wrong.contains(&true) {
            *differences
                .binary_exponents
                // The binary exponent, from the bits.
                .entry(((value.to_bits() >> 52) & 0x7ff) as i32 - 1023)
                .or_default() += 1;
            if differences.examples.len() < 40 {
                let cut = |s: &str| s.chars().take(48).collect::<String>();
                differences.examples.push(format!(
                    "{bits:016x}: Double.toString {} / {}, %.6f {} / {}, toPlainString {} / {} \
                     (Java / here)",
                    cut(fields[1]),
                    cut(&to_string),
                    cut(fields[2]),
                    cut(&six),
                    cut(java_plain.unwrap_or("throws")),
                    cut(plain.as_deref().unwrap_or("None")),
                ));
            }
        }
    }
    differences
}

#[test]
fn every_recorded_value_is_formatted_as_java_formats_it() {
    let differences = compare(
        &common::repository().join("tests/golden/java11/number-formatting/expected/formatted.tsv"),
    );
    assert!(
        differences.lines > 5_000,
        "only {} lines",
        differences.lines
    );
    assert!(differences.none(), "{}", differences.report());
}

/// The recorded values have to include those that tell the JDK 11 digits from the
/// shortest digits, which Rust prints; otherwise the test above would pass for a
/// formatter that is wrong.
#[test]
fn the_recorded_values_include_those_that_a_shortest_digits_formatter_gets_wrong() {
    let path =
        common::repository().join("tests/golden/java11/number-formatting/expected/formatted.tsv");
    let digits = |text: &str| -> String {
        let mantissa = text.split(['E', 'e']).next().expect("a mantissa");
        let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
        digits.trim_matches('0').to_owned()
    };
    let (mut longer, mut other, mut whole, mut subnormal, mut near_2_84) = (0, 0, 0, 0, 0);
    for line in BufReader::new(File::open(&path).expect("golden file")).lines() {
        let line = line.expect("readable line");
        let mut fields = line.split('\t');
        let bits = u64::from_str_radix(fields.next().expect("bits"), 16).expect("bit pattern");
        let value = f64::from_bits(bits).abs();
        if !value.is_finite() || value == 0.0 {
            continue;
        }
        let java = digits(fields.next().expect("Double.toString"));
        let shortest = digits(&format!("{value:e}"));
        if java == shortest {
            continue;
        }
        if value < f64::MIN_POSITIVE {
            subnormal += 1;
        } else if (two_to(84)..two_to(85)).contains(&value) {
            near_2_84 += 1;
        } else if (two_to(53)..two_to(63)).contains(&value) {
            whole += 1;
        } else if java.len() > shortest.len() {
            longer += 1;
        } else {
            other += 1;
        }
    }
    assert!(longer >= 30, "more digits than needed: {longer}");
    assert!(whole >= 200, "whole numbers from 2^53: {whole}");
    assert!(subnormal >= 5, "subnormal numbers: {subnormal}");
    assert!(near_2_84 >= 8, "from 2^84 to 2^85: {near_2_84}");
    assert!(
        other >= 1,
        "same number of digits, different digits: {other}"
    );
}

/// Compares a file that is not kept in the repository; see the top of this file.
#[test]
#[ignore = "needs JAVA_FORMAT_SWEEP"]
fn sweep() {
    let path = std::env::var_os("JAVA_FORMAT_SWEEP").expect("JAVA_FORMAT_SWEEP names a file");
    let differences = compare(Path::new(&path));
    eprintln!("{}", differences.report());
    assert!(differences.none());
}
