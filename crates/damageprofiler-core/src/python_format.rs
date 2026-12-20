//! Numbers as Python 3 writes them, for the files of PMDtools 0.60.
//!
//! PMDtools writes a fraction with `str(round(x, n))` in its tables and with
//! `print()` in the line of `--first`. Both give Python's `repr` of a float:
//! the fewest digits that read back as the same number, in positional notation
//! when the decimal point falls between 4 places before the first digit and 16
//! places after it, and in scientific notation otherwise, with an exponent of at
//! least two digits (`1e-05`). `round` rounds the exact value of the float and
//! sends an exact tie to the even digit (`round(0.015625, 5)` is `0.01562`).
//!
//! Tested against the Python 3.9.7 of the PMDtools container on 16,888
//! fractions (`tests/golden/python/number-formatting`).

/// The text that Python's `repr` gives for `x`, and `str` and `print` too.
pub fn repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".to_owned();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.to_owned();
    }
    let sign = if x.is_sign_negative() { "-" } else { "" };
    if x == 0.0 {
        return format!("{sign}0.0");
    }
    let shortest = shortest(x.abs());
    let (mantissa, exponent) = shortest
        .split_once('e')
        .expect("the exponent format has an e");
    let exponent: i32 = exponent.parse().expect("a whole exponent");
    let digits: String = mantissa.chars().filter(|&c| c != '.').collect();
    // Where the decimal point falls, counted from the first digit.
    let point = exponent + 1;
    if -4 < point && point <= 16 {
        let length = digits.len() as i32;
        if point <= 0 {
            format!("{sign}0.{}{digits}", "0".repeat((-point) as usize))
        } else if point < length {
            let (whole, fraction) = digits.split_at(point as usize);
            format!("{sign}{whole}.{fraction}")
        } else {
            format!("{sign}{digits}{}.0", "0".repeat((point - length) as usize))
        }
    } else {
        let (first, rest) = digits.split_at(1);
        let mantissa = if rest.is_empty() {
            first.to_owned()
        } else {
            format!("{first}.{rest}")
        };
        let direction = if exponent < 0 { '-' } else { '+' };
        format!("{sign}{mantissa}e{direction}{:02}", exponent.unsigned_abs())
    }
}

/// The fewest digits that read back as `x`, in Rust's exponent format
/// (`1.5625e-2`), with Python's choice between two such texts.
///
/// Rust's exponent format gives the fewest digits, as Python does. Where `x`
/// lies exactly halfway between two texts of that many digits, Python takes
/// the one that ends in an even digit and Rust can take the other:
/// 79057/131072 is 0.60315704345703125, which Python writes
/// `0.6031570434570312` and Rust `6.031570434570313e-1`. Rust's format with a precision rounds the exact
/// value with ties to the even digit, so it gives Python's text, whenever
/// that reads back as `x` too.
fn shortest(x: f64) -> String {
    let fewest = format!("{x:e}");
    let digits = fewest.split_once('e').map_or(0, |(mantissa, _)| {
        mantissa.bytes().filter(u8::is_ascii_digit).count()
    });
    let even = format!("{x:.*e}", digits.saturating_sub(1));
    if even.parse::<f64>() == Ok(x) {
        even
    } else {
        fewest
    }
}

/// The text of Python's `str(round(x, digits))`.
pub fn round(x: f64, digits: usize) -> String {
    if !x.is_finite() {
        return repr(x);
    }
    // Rust's fixed format rounds the exact value of the float to the digits
    // asked for and sends a tie to the even digit, as Python's round does;
    // the text is then read back as the float nearest to it.
    let rounded: f64 = format!("{x:.digits$}")
        .parse()
        .expect("a number reads back");
    repr(rounded)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn floats_are_written_as_python_writes_them() {
        for (x, text) in [
            (0.0, "0.0"),
            (-0.0, "-0.0"),
            (1.0, "1.0"),
            (0.5, "0.5"),
            (0.0001, "0.0001"),
            (0.00001, "1e-05"),
            (0.000015, "1.5e-05"),
            (1.0 / 3.0, "0.3333333333333333"),
            (1e16, "1e+16"),
            (1234.5, "1234.5"),
            (123_456_789_012_345.0, "123456789012345.0"),
            (1e15, "1000000000000000.0"),
            (f64::NAN, "nan"),
            (79057.0 / 131_072.0, "0.6031570434570312"),
        ] {
            assert_eq!(repr(x), text, "{x}");
        }
    }

    #[test]
    fn ties_go_to_the_even_digit() {
        assert_eq!(round(0.015625, 5), "0.01562");
        assert_eq!(round(0.046875, 5), "0.04688");
        assert_eq!(round(0.125, 2), "0.12");
        assert_eq!(round(0.00004, 4), "0.0");
        assert_eq!(round(0.00007, 5), "7e-05");
    }
}
