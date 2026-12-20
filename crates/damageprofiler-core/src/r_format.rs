//! Numbers as R's `write.table` writes them, for the frequency files of
//! mapDamage 2.2.3.
//!
//! mapDamage writes `5pCtoT_freq.txt` and `3pGtoA_freq.txt` from R, and R
//! writes a double with at most 15 significant digits: as few as R finds
//! enough, so `0.5` and not `0.500000000000000`. It writes the number in fixed
//! notation unless scientific notation is narrower, so `0.001` stays as it is
//! and `0.0005` becomes `5e-04`.
//!
//! How many digits are enough R decides in 80-bit `long double` arithmetic,
//! as the R of the mapDamage container does on x86-64 Linux: it multiplies
//! the number by a power of ten to have fifteen digits before the point,
//! rounds to an integer and drops the zeros at its end. Two things make that
//! differ from exact rounding for a number within a hair of a tie at the
//! fifteenth digit. The product is rounded to the 64 bits of a `long double`.
//! And R's powers of ten are `double` constants, which from 10^23 on are not
//! the powers themselves. So R writes 32/79 as `0.40506329113924`, where the
//! fifteenth digit would be a 1, and 1/130000001 with fifteen digits, the last
//! a 0, where fourteen would do. This module takes the same steps with
//! integers, which hold every bit of them. The digits themselves are then
//! written by exact rounding, as `sprintf` does.
//!
//! It is written for the fractions of mapDamage's frequency files. From 10 up
//! R also checks whether rounding makes a number wider, which this module
//! does not.
//!
//! What R writes was taken from the R 4.4.2 of the mapDamage container;
//! `tests/golden/r/number-formatting` holds 16,888 of its fractions, and
//! `tests/r_format_against_r.rs` compares them.

/// The significant digits R writes at most, `DBL_DIG`.
const DIGITS: i32 = 15;

/// R's table of powers of ten, `double` constants: exact up to 10^22, the
/// nearest `double` above.
const TENS: [f64; 28] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
    1e17, 1e18, 1e19, 1e20, 1e21, 1e22, 1e23, 1e24, 1e25, 1e26, 1e27,
];

/// The mantissa and power of two of a positive finite double.
fn parts(x: f64) -> (u128, i32) {
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = u128::from(bits & ((1 << 52) - 1));
    if biased == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), biased - 1075)
    }
}

/// A positive number as a `long double` holds it: `mantissa * 2^exponent`,
/// the mantissa of at most 64 bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Extended {
    mantissa: u128,
    exponent: i32,
}

impl Extended {
    /// `mantissa * 2^exponent` rounded to 64 significant bits, to the
    /// nearest and on a tie to the even one.
    fn rounded(mantissa: u128, exponent: i32) -> Self {
        let bits = 128 - mantissa.leading_zeros();
        if bits <= 64 {
            return Self { mantissa, exponent };
        }
        let shift = bits - 64;
        let mut kept = mantissa >> shift;
        let rest = mantissa & ((1 << shift) - 1);
        let half = 1 << (shift - 1);
        if rest > half || (rest == half && kept & 1 == 1) {
            kept += 1;
        }
        let mut exponent = exponent + shift as i32;
        if kept >> 64 != 0 {
            kept >>= 1;
            exponent += 1;
        }
        Self {
            mantissa: kept,
            exponent,
        }
    }

    /// Whether the number is below `limit`.
    fn below(self, limit: u64) -> bool {
        if self.exponent >= 0 {
            // Only for numbers far above any limit given here.
            return false;
        }
        let shift = self.exponent.unsigned_abs();
        if shift >= 64 {
            return true;
        }
        self.mantissa < u128::from(limit) << shift
    }

    /// The nearest integer, on a tie the even one, as `nearbyintl` rounds.
    fn nearest_integer(self) -> u128 {
        if self.exponent >= 0 {
            return self.mantissa << self.exponent;
        }
        let shift = self.exponent.unsigned_abs();
        if shift >= 128 {
            return 0;
        }
        let whole = self.mantissa >> shift;
        let rest = self.mantissa & ((1 << shift) - 1);
        let half = 1 << (shift - 1);
        if rest > half || (rest == half && whole & 1 == 1) {
            whole + 1
        } else {
            whole
        }
    }
}

/// The power of ten of the first significant digit of `r`, as
/// `floor(log10(r))` gives it: the exponent of the shortest decimal that
/// reads back as `r`.
fn decimal_exponent(r: f64) -> i32 {
    let shortest = format!("{r:e}");
    let (_, exponent) = shortest.split_once('e').expect("Rust writes an exponent");
    exponent.parse().expect("a whole exponent")
}

/// The significant digits R finds in `r > 0`, and the power of ten of the
/// first of them.
fn significant(r: f64) -> (i32, i32) {
    let mut scale = decimal_exponent(r) - DIGITS + 1;
    let alpha = if scale <= 0 && scale.unsigned_abs() < TENS.len() as u32 {
        // r times R's power of ten: two mantissas of 53 bits, so the product
        // is exact before it is rounded to 64.
        let (mantissa, exponent) = parts(r);
        let (power, power_exponent) = parts(TENS[scale.unsigned_abs() as usize]);
        let mut scaled = Extended::rounded(mantissa * power, exponent + power_exponent);
        if scaled.below(10u64.pow(DIGITS as u32 - 1)) {
            scaled = Extended::rounded(scaled.mantissa * 10, scaled.exponent);
            scale -= 1;
        }
        scaled.nearest_integer()
    } else {
        // Numbers from 10^15 up and below about 10^-13, which mapDamage does
        // not write: rounded exactly, which R may do otherwise in the last
        // digit.
        let digits = format!("{:.*e}", DIGITS as usize - 1, r);
        let (mantissa, exponent) = digits.split_once('e').expect("Rust writes an exponent");
        scale = exponent.parse::<i32>().expect("a whole exponent") - DIGITS + 1;
        mantissa.replace('.', "").parse().expect("digits")
    };
    let mut count = DIGITS;
    let mut rest = alpha;
    while count > 0 && rest % 10 == 0 {
        rest /= 10;
        count -= 1;
    }
    if count == 0 {
        // Rounded up to the next power of ten.
        count = 1;
        scale += 1;
    }
    (count, scale + DIGITS - 1)
}

/// `x` as `write.table` writes a double. `x` is finite.
pub fn write_table(x: f64) -> String {
    debug_assert!(x.is_finite(), "R writes {x} otherwise");
    if x == 0.0 {
        return "0".to_owned();
    }
    let negative = i32::from(x < 0.0);
    let (digits, power) = significant(x.abs());

    // The widths of both notations, as formatReal works them out for one
    // number; fixed wins a tie.
    let before_point = power + 1;
    let after_point = (digits - before_point).max(0);
    let left = if before_point <= 0 {
        negative + 1
    } else {
        negative + before_point
    };
    let fixed_width = left + after_point + i32::from(after_point != 0);
    let exponent_digits = if before_point > 100 || before_point <= -99 {
        2
    } else {
        1
    };
    let decimals = digits - 1;
    let scientific_width = negative + i32::from(decimals > 0) + decimals + 4 + exponent_digits;

    if fixed_width <= scientific_width {
        format!("{:.*}", after_point as usize, x)
    } else {
        let written = format!("{:.*e}", decimals as usize, x);
        let (mantissa, exponent) = written.split_once('e').expect("Rust writes an exponent");
        let exponent: i32 = exponent.parse().expect("a whole exponent");
        let sign = if exponent < 0 { '-' } else { '+' };
        let width = if exponent_digits == 2 { 3 } else { 2 };
        format!("{mantissa}e{sign}{:0width$}", exponent.unsigned_abs())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_unless_scientific_is_narrower() {
        for (x, written) in [
            (0.0, "0"),
            (1.0, "1"),
            (0.5, "0.5"),
            (1.0 / 3.0, "0.333333333333333"),
            (2.0 / 3.0, "0.666666666666667"),
            (0.001, "0.001"),
            (0.0005, "5e-04"),
            (1.0 / 30_000.0, "3.33333333333333e-05"),
            (1.0 / 9_999.0, "0.0001000100010001"),
            (0.999_999_999_999_999_9, "1"),
            (-0.25, "-0.25"),
            (1e-120, "1e-120"),
        ] {
            assert_eq!(write_table(x), written, "{x:e}");
        }
    }

    #[test]
    fn the_scaling_rounds_as_a_long_double() {
        // 32/79 * 10^15 is 405063291139240.500005...: a long double keeps
        // 15 bits after the point there, too few for the tail, and the tie
        // goes to the even integer.
        assert_eq!(write_table(32.0 / 79.0), "0.40506329113924");
        // 1/130000001 * 10^23 is 769230763313609.51..., but R multiplies by
        // the double nearest 10^23, which is smaller, and gets ...609.45. So
        // it finds fifteen digits and writes the last as exact rounding has
        // it.
        assert_eq!(write_table(1.0 / 130_000_001.0), "7.69230763313610e-09");
    }
}
