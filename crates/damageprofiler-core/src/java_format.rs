//! Numbers written the way the Java runtime of DamageProfiler 1.1 writes them.
//!
//! The legacy output files have to agree with the Java tool byte for byte, and
//! the Java tool formats its numbers in three ways:
//!
//! | Java | Used for | Here |
//! | --- | --- | --- |
//! | `Double.toString(d)` | `misincorporation.txt`, `DNA_comp_genome.txt`, `dmgprof.json` | [`double_to_string`] |
//! | `String.format("%.6f", d)` | `5p_freq_misincorporations.txt`, `3p_freq_misincorporations.txt` | [`format_6f`] |
//! | `BigDecimal.valueOf(d).toPlainString()` | `5pCtoT_freq.txt`, `3pGtoA_freq.txt` | [`plain_string`] |
//!
//! The reference is OpenJDK 11.0.9.1, the runtime of the pinned container. What
//! it prints for about six thousand values is stored in
//! `tests/golden/java11/number-formatting` and compared in
//! `tests/java_format_against_java.rs`.
//!
//! All three start from the same decimal digits of the value. `Double.toString`
//! lays them out; `%.6f` rounds *those digits* half-up to six places, which is
//! not always what rounding the exact binary value gives; `BigDecimal.valueOf`
//! parses the text of `Double.toString` again.
//!
//! # The digits are not the shortest ones
//!
//! Before JDK 19, `Double.toString` did not always print the shortest decimal
//! that reads back as the same double, which is what Rust, Python and newer
//! JDKs print. A frequency of 2^-24 is `5.9604644775390625E-8` in the Java tool's
//! files and `5.960464477539063e-8` elsewhere. The rules that produce the JDK 11
//! digits are listed at `jdk11_digits` in this file. They were worked out from
//! the JDK's output alone: a first set of 1.26 million values to find them, and
//! a second set of five million to check this code, with all three formats and
//! no difference left. The second set had a thousand random values at every
//! binary exponent, 1.5 million quotients of two counts, and counts up to 2^70.
//! Nothing here is translated from the JDK's source.

/// A non-negative integer of any size, for exact digit generation.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Big(Vec<u32>);

impl Big {
    fn from_u64(value: u64) -> Self {
        let mut big = Self(vec![value as u32, (value >> 32) as u32]);
        big.trim();
        big
    }

    fn trim(&mut self) {
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
    }

    fn shl(&self, bits: u32) -> Self {
        let (limbs, shift) = ((bits / 32) as usize, bits % 32);
        let mut out = vec![0u32; limbs];
        let mut carry = 0u32;
        for &limb in &self.0 {
            out.push((limb << shift) | carry);
            carry = if shift == 0 { 0 } else { limb >> (32 - shift) };
        }
        out.push(carry);
        let mut big = Self(out);
        big.trim();
        big
    }

    fn mul_small(&mut self, factor: u32) {
        let mut carry = 0u64;
        for limb in &mut self.0 {
            let product = u64::from(*limb) * u64::from(factor) + carry;
            *limb = product as u32;
            carry = product >> 32;
        }
        if carry > 0 {
            self.0.push(carry as u32);
        }
    }

    fn add(&self, other: &Self) -> Self {
        let mut out = Vec::with_capacity(self.0.len().max(other.0.len()) + 1);
        let mut carry = 0u64;
        for i in 0..self.0.len().max(other.0.len()) {
            let sum = u64::from(self.0.get(i).copied().unwrap_or(0))
                + u64::from(other.0.get(i).copied().unwrap_or(0))
                + carry;
            out.push(sum as u32);
            carry = sum >> 32;
        }
        out.push(carry as u32);
        let mut big = Self(out);
        big.trim();
        big
    }

    /// `self -= other`; `other` must not be larger.
    fn sub_assign(&mut self, other: &Self) {
        let mut borrow = 0i64;
        for (i, limb) in self.0.iter_mut().enumerate() {
            let difference =
                i64::from(*limb) - i64::from(other.0.get(i).copied().unwrap_or(0)) - borrow;
            borrow = i64::from(difference < 0);
            *limb = difference.rem_euclid(1 << 32) as u32;
        }
        debug_assert_eq!(borrow, 0, "subtraction below zero");
        self.trim();
    }
}

impl Ord for Big {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0
            .len()
            .cmp(&other.0.len())
            .then_with(|| self.0.iter().rev().cmp(other.0.iter().rev()))
    }
}

impl PartialOrd for Big {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// The decimal digits of a finite, non-zero double: `0.d1 d2 … × 10^exponent`.
struct Digits {
    /// ASCII digits without leading or trailing zeros; at least one.
    digits: Vec<u8>,
    /// Position of the decimal point relative to the first digit.
    exponent: i32,
}

impl Digits {
    fn of_integer(text: String, dropped: usize) -> Self {
        let exponent = (text.len() + dropped) as i32;
        let mut digits = text.into_bytes();
        while digits.len() > 1 && digits.last() == Some(&b'0') {
            digits.pop();
        }
        Self { digits, exponent }
    }
}

/// Whether the JDK's sum of remainder and gap wraps around for this value.
///
/// For mantissa × 2^32, the values from 2^84 up to 2^85, the JDK behaves as if
/// it added the two as signed 64-bit numbers in units where the scale is
/// 2 × 5^26: from 2^63 on, the sum counts as negative and the next digit up as
/// not acceptable. The last digit is then left as it is although one more
/// would be nearer: `2.1921124692301546E25` for 21921124692301546975657984.
/// About one value in thirty of that range is affected, and none outside it
/// among the values compared.
fn wraps(exponent: i32, reach: &Big, scale: &Big) -> bool {
    if exponent != 32 {
        return false;
    }
    // reach / scale × 2 × 5^26 ≥ 2^63
    let mut left = reach.shl(1);
    left.mul_small(5u32.pow(13));
    left.mul_small(5u32.pow(13));
    left >= scale.shl(63)
}

/// The digits OpenJDK 11 produces for a finite, non-zero magnitude.
///
/// The method is the one of Steele and White ("How to print floating-point
/// numbers accurately", 1990): generate the digits of the exact value until the
/// remainder shows that the digits so far, or the digits so far plus one in the
/// last place, lie closer to the value than half the gap to the next double.
/// The JDK's version of it has properties that a shortest-digits routine does
/// not have, and that are visible in its output:
///
/// 1. The interval is open. A decimal that lies exactly half-way between two
///    doubles is not accepted, although it would read back as the even one:
///    the double nearest to 10^23 is `9.999999999999999E22`.
/// 2. Below a power of two the doubles lie twice as dense as above it. The JDK
///    uses the smaller gap on both sides, also for subnormal numbers, where
///    the two gaps are in fact equal. So 2^-24 is `5.9604644775390625E-8` where
///    sixteen digits would do.
/// 3. When the digits so far and the next ones up are both acceptable, the
///    nearer wins, and an exact tie goes to the even digit.
/// 4. A whole number from 2^53 up to 2^63 is written from its exact digits,
///    with the last one or two dropped and rounded according to its size.
/// 5. A value that will be written in scientific notation gets a second digit
///    generated even when one identifies it: the smallest double is `4.9E-324`.
///    The exception is a value so close below a power of ten that the power
///    lies within the interval. The second-smallest double, 9.88 × 10^-324, is
///    `1.0E-323`. Only the first few subnormal numbers can show either.
/// 6. The values from 2^84 up to 2^85 sometimes keep a last digit that is one
///    too low; see [`wraps`].
fn jdk11_digits(magnitude: f64) -> Digits {
    debug_assert!(magnitude.is_finite() && magnitude > 0.0);
    let bits = magnitude.to_bits();
    let raw_exponent = ((bits >> 52) & 0x7ff) as i32;
    let fraction = bits & ((1 << 52) - 1);
    // magnitude = mantissa × 2^exponent
    let (mantissa, exponent) = if raw_exponent == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1 << 52), raw_exponent - 1075)
    };

    // Rule 4: whole numbers below 2^63.
    if (0..=10).contains(&exponent) {
        let value = mantissa << exponent;
        // Digits that the JDK treats as noise for a 53-bit mantissa shifted this far.
        const DROPPED: [usize; 11] = [0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2];
        let dropped = if value >= 1 << 53 {
            DROPPED[exponent as usize]
        } else {
            0
        };
        let scale = 10u64.pow(dropped as u32);
        // Half-up; a tie cannot occur, because the value is a multiple of 2^exponent.
        let kept = (value + scale / 2) / scale;
        return Digits::of_integer(kept.to_string(), dropped);
    }
    if exponent < 0 && exponent > -64 && mantissa & ((1 << -exponent) - 1) == 0 {
        return Digits::of_integer((mantissa >> -exponent).to_string(), 0);
    }

    // remainder / scale is the value, gap / scale half the distance to the next double.
    let (mut remainder, mut scale, mut gap) = if exponent >= 0 {
        let exponent = exponent as u32;
        (
            Big::from_u64(mantissa).shl(exponent + 1),
            Big::from_u64(2),
            Big::from_u64(1).shl(exponent),
        )
    } else {
        (
            Big::from_u64(mantissa).shl(1),
            Big::from_u64(1).shl((1 - exponent) as u32),
            Big::from_u64(1),
        )
    };
    // Rule 2: halving the gap is doubling the other two.
    if mantissa.is_power_of_two() {
        remainder = remainder.shl(1);
        scale = scale.shl(1);
    }

    // Bring the value into [1/10, 1): after this, value = 0.d1 d2 … × 10^decimal.
    let mut decimal = 0i32;
    while remainder >= scale {
        scale.mul_small(10);
        decimal += 1;
    }
    loop {
        let mut next = remainder.clone();
        next.mul_small(10);
        if next >= scale {
            break;
        }
        remainder = next;
        gap.mul_small(10);
        decimal -= 1;
    }

    let scientific = !(-2..=7).contains(&decimal);
    // Rule 5: the next power of ten lies inside the interval.
    let power_of_ten_in_reach = remainder.add(&gap) > scale;
    let mut digits: Vec<u8> = Vec::with_capacity(18);
    loop {
        remainder.mul_small(10);
        gap.mul_small(10);
        let mut digit = 0u8;
        while remainder >= scale {
            remainder.sub_assign(&scale);
            digit += 1;
        }
        let mut low = remainder < gap;
        let reach = remainder.add(&gap);
        let mut high = reach > scale && !wraps(exponent, &reach, &scale);
        if scientific && digits.is_empty() && !power_of_ten_in_reach {
            low = false;
            high = false;
        }
        if !low && !high {
            digits.push(digit);
            continue;
        }
        if high {
            let twice = remainder.shl(1);
            let up = !low
                || match twice.cmp(&scale) {
                    std::cmp::Ordering::Greater => true,
                    std::cmp::Ordering::Equal => digit % 2 == 1,
                    std::cmp::Ordering::Less => false,
                };
            digit += u8::from(up);
        }
        digits.push(digit);
        break;
    }
    // A last digit of ten carries.
    let mut at = digits.len() - 1;
    while digits[at] == 10 {
        digits[at] = 0;
        if at == 0 {
            digits.insert(0, 1);
            decimal += 1;
            break;
        }
        at -= 1;
        digits[at] += 1;
    }
    while digits.len() > 1 && digits.last() == Some(&0) {
        digits.pop();
    }
    Digits {
        digits: digits.into_iter().map(|d| d + b'0').collect(),
        exponent: decimal,
    }
}

/// `Double.toString(value)`.
///
/// * `NaN`, `Infinity`, `-Infinity`, `0.0`, `-0.0`.
/// * From 10^-3 up to but excluding 10^7: plain notation with at least one digit
///   after the point, `12.0`.
/// * Otherwise computerised scientific notation with at least one digit after
///   the point, `1.0E7`, `1.234E-5`.
pub fn double_to_string(value: f64) -> String {
    if value.is_nan() {
        return "NaN".into();
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    if value.is_infinite() {
        return format!("{sign}Infinity");
    }
    if value == 0.0 {
        return format!("{sign}0.0");
    }
    let Digits { digits, exponent } = jdk11_digits(value.abs());
    let digits = std::str::from_utf8(&digits).expect("ASCII digits");
    let mut out = String::from(sign);
    if (1..=7).contains(&exponent) {
        let point = exponent as usize;
        if digits.len() > point {
            out.push_str(&digits[..point]);
            out.push('.');
            out.push_str(&digits[point..]);
        } else {
            out.push_str(digits);
            out.extend(std::iter::repeat_n('0', point - digits.len()));
            out.push_str(".0");
        }
    } else if (-2..=0).contains(&exponent) {
        out.push_str("0.");
        out.extend(std::iter::repeat_n('0', -exponent as usize));
        out.push_str(digits);
    } else {
        out.push_str(&digits[..1]);
        out.push('.');
        out.push_str(if digits.len() > 1 { &digits[1..] } else { "0" });
        out.push('E');
        out.push_str(&(exponent - 1).to_string());
    }
    out
}

/// `String.format("%.6f", value)` in an English locale.
///
/// Java rounds the digits of `Double.toString` half-up, so `0.0000005` becomes
/// `0.000001` although the double nearest to 0.0000005 lies below it.
pub fn format_6f(value: f64) -> String {
    const PLACES: i32 = 6;
    if value.is_nan() {
        return "NaN".into();
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    if value.is_infinite() {
        return format!("{sign}Infinity");
    }
    if value == 0.0 {
        return format!("{sign}0.000000");
    }
    let Digits {
        mut digits,
        mut exponent,
    } = jdk11_digits(value.abs());
    // Digits kept: those before the point and six after it.
    let keep = exponent + PLACES;
    if keep < 0 {
        digits.clear();
    } else if (keep as usize) < digits.len() {
        let round_up = digits[keep as usize] >= b'5';
        digits.truncate(keep as usize);
        if round_up {
            let mut at = digits.len();
            loop {
                if at == 0 {
                    // 999…9 became 1000…0: one more digit before the point.
                    digits.insert(0, b'1');
                    exponent += 1;
                    break;
                }
                at -= 1;
                if digits[at] == b'9' {
                    digits[at] = b'0';
                } else {
                    digits[at] += 1;
                    break;
                }
            }
        }
    }
    let mut out = String::from(sign);
    let digit = |index: i32| -> char {
        usize::try_from(index)
            .ok()
            .and_then(|i| digits.get(i))
            .map_or('0', |&d| d as char)
    };
    if exponent <= 0 {
        out.push('0');
    } else {
        out.extend((0..exponent).map(digit));
    }
    out.push('.');
    out.extend((exponent..exponent + PLACES).map(digit));
    out
}

/// `BigDecimal.valueOf(value).toPlainString()`, or `None` where Java throws a
/// `NumberFormatException`: for NaN and the infinities.
///
/// `BigDecimal.valueOf` parses the text of `Double.toString`, so the digits are
/// the same, written without an exponent. The trailing `.0` of a value in
/// scientific notation is kept as a digit: `1.0E-5` becomes `0.000010`, and
/// `1.0E7` becomes `10000000`. Zero is `0.0`, with or without a sign.
pub fn plain_string(value: f64) -> Option<String> {
    if !value.is_finite() {
        return None;
    }
    let text = double_to_string(value);
    let (negative, text) = match text.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, text.as_str()),
    };
    let (mantissa, exponent) = match text.split_once('E') {
        Some((mantissa, exponent)) => (mantissa, exponent.parse::<i64>().expect("exponent")),
        None => (text, 0),
    };
    let (integer, fraction) = mantissa
        .split_once('.')
        .expect("Double.toString has a point");
    // The number is `unscaled × 10^-scale`.
    let unscaled = format!("{integer}{fraction}");
    let unscaled = unscaled.trim_start_matches('0');
    let scale = fraction.len() as i64 - exponent;
    let zero = unscaled.is_empty();
    let unscaled = if zero { "0" } else { unscaled };

    let mut out = String::new();
    if negative && !zero {
        out.push('-');
    }
    if scale <= 0 {
        out.push_str(unscaled);
        out.extend(std::iter::repeat_n('0', (-scale) as usize));
    } else if unscaled.len() as i64 > scale {
        let point = unscaled.len() - scale as usize;
        out.push_str(&unscaled[..point]);
        out.push('.');
        out.push_str(&unscaled[point..]);
    } else {
        out.push_str("0.");
        out.extend(std::iter::repeat_n('0', scale as usize - unscaled.len()));
        out.push_str(unscaled);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fixed sequence of bit patterns (SplitMix64).
    fn patterns(count: usize) -> impl Iterator<Item = u64> {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        std::iter::repeat_with(move || {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        })
        .take(count)
    }

    fn big(value: u128) -> Big {
        let mut big = Big((0..4).map(|limb| (value >> (32 * limb)) as u32).collect());
        big.trim();
        big
    }

    #[test]
    fn big_integers_agree_with_u128() {
        let numbers: Vec<u128> = patterns(40)
            .zip(patterns(80).skip(40))
            .map(|(high, low)| (u128::from(high >> 8) << 64 | u128::from(low)) >> (low % 100))
            .chain([
                0,
                1,
                u128::from(u32::MAX),
                u128::from(u32::MAX) + 1,
                u128::from(u64::MAX),
            ])
            .collect();
        for &a in &numbers {
            assert_eq!(Big::from_u64(a as u64), big(a & u128::from(u64::MAX)));
            for shift in [0, 1, 31, 32, 33, 64] {
                if a.leading_zeros() >= shift {
                    assert_eq!(big(a).shl(shift), big(a << shift), "{a} << {shift}");
                }
            }
            for factor in [0u32, 1, 10, 1_220_703_125, u32::MAX] {
                if let Some(product) = a.checked_mul(u128::from(factor)) {
                    let mut scaled = big(a);
                    scaled.mul_small(factor);
                    scaled.trim();
                    assert_eq!(scaled, big(product), "{a} × {factor}");
                }
            }
            for &b in &numbers {
                assert_eq!(big(a).cmp(&big(b)), a.cmp(&b), "{a} against {b}");
                if let Some(sum) = a.checked_add(b) {
                    assert_eq!(big(a).add(&big(b)), big(sum), "{a} + {b}");
                }
                if a >= b {
                    let mut difference = big(a);
                    difference.sub_assign(&big(b));
                    assert_eq!(difference, big(a - b), "{a} - {b}");
                }
            }
        }
    }

    /// Whatever digits Java chooses, they identify the value.
    #[test]
    fn text_reads_back_as_the_same_double() {
        let ordinary = patterns(20_000).map(|bits| (bits >> 11) as f64 / (1u64 << 53) as f64);
        let any = patterns(23_000)
            .skip(20_000)
            .map(f64::from_bits)
            .filter(|v| v.is_finite());
        for value in ordinary.chain(any) {
            let text = double_to_string(value);
            assert_eq!(text.parse::<f64>().ok(), Some(value), "{text}");
            let plain = plain_string(value).expect("finite");
            assert_eq!(plain.parse::<f64>().ok(), Some(value), "{plain}");
            assert!(!plain.contains(['E', 'e']), "{plain}");
        }
    }

    #[test]
    fn six_places_are_within_half_a_unit_of_the_value() {
        for bits in patterns(20_000) {
            let value = (bits >> 11) as f64 / (1u64 << 53) as f64 * 1000.0 - 500.0;
            let text = format_6f(value);
            let (_, fraction) = text.split_once('.').expect("a point");
            assert_eq!(fraction.len(), 6, "{text}");
            let printed: f64 = text.parse().expect("a number");
            assert!(
                (printed - value).abs() <= 0.000_000_500_001,
                "{value} as {text}"
            );
        }
    }

    #[test]
    fn values_that_are_not_numbers() {
        assert_eq!(plain_string(f64::NAN), None);
        assert_eq!(plain_string(f64::INFINITY), None);
        assert_eq!(plain_string(f64::NEG_INFINITY), None);
    }
}
