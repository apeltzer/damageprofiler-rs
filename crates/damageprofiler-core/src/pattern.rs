//! Whether the damage of the reads looks like the library they were counted as.
//!
//! The kind of library is an option, `--library` and `--treatment`, and is
//! never taken from the reads: the curves and tables are those of the options.
//! This module checks the options against the reads. From the count tensor it
//! takes eight rates, at the ends of the molecule and in and outside CpG
//! context, and calls the strandedness and the UDG treatment that they show.
//! Without enough sites, or without a clear pattern, as in modern DNA, there is
//! no call. A call never changes what is counted.
//!
//! The rates, rules and cutoffs are those of the mode check of pmdshodh 0.4.2
//! (<https://github.com/dpatel511/pmdshodh>, MIT licence), which set them on
//! real libraries: double- and single-stranded, untreated, UDG-half and full
//! UDG, and modern DNA. They are taken over here as that tool has them; the
//! sites they are applied to differ in a few cases (`deviations.md`, D-36 and
//! D-37).

use crate::counts::{Counts, End, Symbol};
use crate::library::{Library, Strandedness, Treatment};
use crate::record::Strand;
use crate::view::Context;

/// Fewest sites behind every rate that a call uses.
pub const MIN_SITES: u64 = 500;
/// A call needs a two-proportion z statistic of at least this.
pub const MIN_Z: f64 = 5.0;
/// Strandedness: the larger of the 3' rates must exceed the smaller by this
/// much…
pub const LIBRARY_MIN_DIFFERENCE: f64 = 0.005;
/// …and be at least this many times as large.
pub const LIBRARY_MIN_RATIO: f64 = 2.0;
/// Treatment: the 5' non-CpG `C>T` at the first base must lie this far above
/// the background for a call of untreated or UDG-half.
pub const DAMAGED_MIN_EXCESS: f64 = 0.04;
/// The excess at the second base over that at the first: below this is
/// UDG-half…
pub const HALF_MAX_RATIO: f64 = 0.15;
/// …and above this untreated.
pub const NONE_MIN_RATIO: f64 = 0.35;
/// Full UDG: the excess at the first base is below this…
pub const FULL_MAX_EXCESS: f64 = 0.02;
/// …and `C>T` at a first base in CpG context is above that outside CpG
/// context by this much…
pub const FULL_MIN_CPG_DIFFERENCE: f64 = 0.02;
/// …and at least this many times as large.
pub const FULL_MIN_CPG_RATIO: f64 = 3.0;
/// The positions from the 5' end, counted from 0, that make the background
/// of the treatment check: bases 21 to 25. In a window of fewer than 25
/// positions they are not counted, and the treatment is not called.
pub const BACKGROUND: std::ops::RangeInclusive<u32> = 20..=24;

/// Sites of a reference base, and at how many of them the read shows it
/// changed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Sites {
    /// Reference bases under an `A`, `C`, `G` or `T` of the read.
    pub sites: u64,
    /// Those of them under the changed base.
    pub changed: u64,
}

impl Sites {
    /// The share of the sites that are changed; `None` without sites.
    pub fn rate(self) -> Option<f64> {
        (self.sites > 0).then_some(self.changed as f64 / self.sites as f64)
    }

    /// The sites of `reference` under a base of the read at `position` of
    /// `end`, on both strands, and those under `changed`; in `context` only
    /// if it is given.
    fn of(
        counts: &Counts,
        end: End,
        position: u32,
        reference: Symbol,
        changed: Symbol,
        context: Option<Context>,
    ) -> Self {
        let mut sites = Self::default();
        for strand in [Strand::Forward, Strand::Reverse] {
            for read in Symbol::BASES {
                let count = match context {
                    Some(context) => {
                        counts.get_in_context(end, strand, position, reference, read, context)
                    }
                    None => counts.get(end, strand, position, reference, read),
                };
                sites.sites += count;
                if read == changed {
                    sites.changed += count;
                }
            }
        }
        sites
    }

    fn add(self, other: Self) -> Self {
        Self {
            sites: self.sites + other.sites,
            changed: self.changed + other.changed,
        }
    }
}

/// The sites that the check compares, from both strands.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PatternCounts {
    /// 5' `C>T` at the first base, at a C outside CpG context.
    pub five_first: Sites,
    /// 5' `C>T` at the second base, at a C outside CpG context.
    pub five_second: Sites,
    /// 5' `C>T` at bases 21 to 25 ([`BACKGROUND`]) together, at Cs outside
    /// CpG context; no sites in a window of fewer than 25 positions.
    pub five_background: Sites,
    /// 5' `C>T` at the first base, at a C in CpG context.
    pub five_first_cpg: Sites,
    /// 3' `C>T` at the last base, in any context.
    pub three_c_to_t: Sites,
    /// 3' `G>A` at the last base, in any context.
    pub three_g_to_a: Sites,
    /// 3' `C>T` at the C of a CpG that ends the molecule: the second base
    /// from the 3' end, before a G.
    pub three_cpg_c_to_t: Sites,
    /// 3' `G>A` at the G of a CpG that ends the molecule: the last base,
    /// after a C.
    pub three_cpg_g_to_a: Sites,
}

impl PatternCounts {
    /// The sites in a count tensor.
    pub fn of(counts: &Counts) -> Self {
        use Symbol::{A, C, G, T};
        let non_cpg = Some(Context::NonCpG);
        let cpg = Some(Context::CpG);
        let five = |position, context| Sites::of(counts, End::Five, position, C, T, context);
        Self {
            five_first: five(0, non_cpg),
            five_second: five(1, non_cpg),
            // All five positions or none: the cutoffs were set on the five.
            five_background: if counts.window() > *BACKGROUND.end() {
                BACKGROUND
                    .map(|position| five(position, non_cpg))
                    .fold(Sites::default(), Sites::add)
            } else {
                Sites::default()
            },
            five_first_cpg: five(0, cpg),
            three_c_to_t: Sites::of(counts, End::Three, 0, C, T, None),
            three_g_to_a: Sites::of(counts, End::Three, 0, G, A, None),
            three_cpg_c_to_t: Sites::of(counts, End::Three, 1, C, T, cpg),
            three_cpg_g_to_a: Sites::of(counts, End::Three, 0, G, A, cpg),
        }
    }
}

/// Two-proportion z statistic of the rate of `a` over that of `b`, with
/// binomial standard errors. Both need sites. Equal rates of 0 or of 1 give
/// NaN, which passes no cutoff.
fn z(a: Sites, b: Sites) -> f64 {
    let (x, y) = (a.rate().unwrap_or(f64::NAN), b.rate().unwrap_or(f64::NAN));
    let error = (x * (1.0 - x) / a.sites as f64 + y * (1.0 - y) / b.sites as f64).sqrt();
    (x - y) / error
}

/// One test of the strandedness: single-stranded where `C>T` exceeds `G>A`
/// at the 3' end, double-stranded in the mirror case, otherwise no call.
fn strandedness_test(c_to_t: Sites, g_to_a: Sites) -> Option<Strandedness> {
    let (x, y) = (c_to_t.rate()?, g_to_a.rate()?);
    if c_to_t.sites < MIN_SITES || g_to_a.sites < MIN_SITES {
        return None;
    }
    let z = z(c_to_t, g_to_a);
    if x - y >= LIBRARY_MIN_DIFFERENCE && x >= LIBRARY_MIN_RATIO * y && z >= MIN_Z {
        Some(Strandedness::Single)
    } else if y - x >= LIBRARY_MIN_DIFFERENCE && y >= LIBRARY_MIN_RATIO * x && -z >= MIN_Z {
        Some(Strandedness::Double)
    } else {
        None
    }
}

/// The strandedness that the 3' ends show, and whether the test at CpG
/// decided it. The test of the last base in any context decides when it
/// calls; otherwise that of the CpG at the end. Opposite calls give none.
pub fn strandedness_of(
    any_context: (Sites, Sites),
    cpg: (Sites, Sites),
) -> (Option<Strandedness>, bool) {
    match (
        strandedness_test(any_context.0, any_context.1),
        strandedness_test(cpg.0, cpg.1),
    ) {
        (Some(first), Some(second)) if first != second => (None, false),
        (Some(first), _) => (Some(first), false),
        (None, second) => (second, second.is_some()),
    }
}

/// The treatment that the 5' end shows, from `C>T` outside CpG context at
/// the first and the second base and at the background, and in CpG context
/// at the first base. Little damage alone is not full UDG: that needs damage
/// at CpG well above the rest.
pub fn treatment_of(
    first: Sites,
    second: Sites,
    background: Sites,
    first_cpg: Sites,
) -> Option<Treatment> {
    if [first, second, background]
        .iter()
        .any(|sites| sites.sites < MIN_SITES)
    {
        return None;
    }
    let (p0, p1, b) = (first.rate()?, second.rate()?, background.rate()?);
    let (e0, e1) = (p0 - b, p1 - b);
    if e0 >= DAMAGED_MIN_EXCESS {
        let ratio = e1 / e0;
        return if ratio < HALF_MAX_RATIO {
            Some(Treatment::Half)
        } else if ratio > NONE_MIN_RATIO {
            Some(Treatment::None)
        } else {
            None
        };
    }
    let c0 = first_cpg.rate()?;
    (e0 < FULL_MAX_EXCESS
        && first_cpg.sites >= MIN_SITES
        && c0 - p0 >= FULL_MIN_CPG_DIFFERENCE
        && c0 >= FULL_MIN_CPG_RATIO * p0
        && z(first_cpg, first) >= MIN_Z)
        .then_some(Treatment::Full)
}

/// What the damage of a set of reads shows.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Pattern {
    /// The sites the calls are made from.
    pub counts: PatternCounts,
    /// The strandedness the 3' ends show, if they show one.
    pub strandedness: Option<Strandedness>,
    /// Whether the CpG at the 3' end decided [`Pattern::strandedness`]: the
    /// last base in any context made no call.
    pub by_cpg: bool,
    /// The treatment the 5' end shows, if it shows one.
    pub treatment: Option<Treatment>,
}

impl Pattern {
    /// The pattern of the reads of a count tensor.
    pub fn of(counts: &Counts) -> Self {
        let counts = PatternCounts::of(counts);
        let (strandedness, by_cpg) = strandedness_of(
            (counts.three_c_to_t, counts.three_g_to_a),
            (counts.three_cpg_c_to_t, counts.three_cpg_g_to_a),
        );
        let treatment = treatment_of(
            counts.five_first,
            counts.five_second,
            counts.five_background,
            counts.five_first_cpg,
        );
        Self {
            counts,
            strandedness,
            by_cpg,
            treatment,
        }
    }

    /// Whether the strandedness seen is that of `library`; `None` without a
    /// call.
    pub fn strandedness_agrees(&self, library: Library) -> Option<bool> {
        self.strandedness
            .map(|strandedness| strandedness == library.strandedness)
    }

    /// Whether the treatment seen is that of `library`; `None` without a
    /// call.
    pub fn treatment_agrees(&self, library: Library) -> Option<bool> {
        self.treatment
            .map(|treatment| treatment == library.treatment)
    }

    /// Whether a call disagrees with `library`.
    pub fn disagrees(&self, library: Library) -> bool {
        self.strandedness_agrees(library) == Some(false)
            || self.treatment_agrees(library) == Some(false)
    }

    /// What the reads show where it disagrees with `library`, one sentence
    /// for each, without a full stop. Empty where nothing disagrees.
    pub fn disagreements(&self, library: Library) -> Vec<String> {
        let counts = &self.counts;
        let mut sentences = Vec::new();
        if let Some(strandedness) = self.strandedness
            && strandedness != library.strandedness
        {
            let (c_to_t, g_to_a, where_seen) = if self.by_cpg {
                (
                    counts.three_cpg_c_to_t,
                    counts.three_cpg_g_to_a,
                    "at a CpG at the 3′ end the reads show",
                )
            } else {
                (
                    counts.three_c_to_t,
                    counts.three_g_to_a,
                    "at the 3′ end the reads show",
                )
            };
            let (more, fewer, kind) = match strandedness {
                Strandedness::Single => (
                    format!("C>T ({})", percent(c_to_t)),
                    format!("G>A ({})", percent(g_to_a)),
                    "single",
                ),
                Strandedness::Double => (
                    format!("G>A ({})", percent(g_to_a)),
                    format!("C>T ({})", percent(c_to_t)),
                    "double",
                ),
            };
            sentences.push(format!(
                "{where_seen} {more} more often than {fewer}, as {kind}-stranded libraries do; \
                 they were counted as --library {}",
                library.strandedness.name()
            ));
        }
        if let Some(treatment) = self.treatment
            && treatment != library.treatment
        {
            let (first, second) = (percent(counts.five_first), percent(counts.five_second));
            let seen = match treatment {
                Treatment::Full => format!(
                    "at the first 5′ base the reads show C>T at {} of Cs in CpG context but at {first} \
                     of the others, as after full UDG treatment",
                    percent(counts.five_first_cpg)
                ),
                Treatment::Half => format!(
                    "outside CpG context the reads show C>T at {first} of the first 5′ bases but at \
                     {second} of the second, as after UDG-half treatment"
                ),
                Treatment::None => format!(
                    "outside CpG context the reads show C>T at {first} of the first 5′ bases and at \
                     {second} of the second, as untreated libraries do"
                ),
            };
            sentences.push(format!(
                "{seen}; they were counted as --treatment {}",
                library.treatment.name()
            ));
        }
        sentences
    }
}

/// What the damage of the reads shows against the kind of library they
/// were counted as.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PatternCheck {
    /// The pattern of all reads.
    pub all: Pattern,
    /// The groups of the tables whose pattern disagrees with the kind of
    /// library, by name, in the order of the tables.
    pub groups: Vec<(String, Pattern)>,
}

/// The most groups that [`PatternCheck::groups_note`] names.
pub const MOST_GROUPS_NAMED: usize = 10;

impl PatternCheck {
    /// A sentence that names the groups whose damage shows another kind of
    /// library than `library`, the first [`MOST_GROUPS_NAMED`] of them;
    /// `None` without such groups.
    pub fn groups_note(&self, library: Library) -> Option<String> {
        let (first, _) = self.groups.first()?;
        let count = self.groups.len();
        let mut names = first.clone();
        for (name, _) in self.groups.iter().take(MOST_GROUPS_NAMED).skip(1) {
            names.push_str(", ");
            names.push_str(name);
        }
        if count > MOST_GROUPS_NAMED {
            names.push_str(&format!(" and {} more", count - MOST_GROUPS_NAMED));
        }
        Some(format!(
            "the damage of {count} {} of the tables shows another kind of library than \
             --library {} --treatment {}: {names} (strata[].pattern in damageprofiler-rs.json)",
            if count == 1 { "group" } else { "groups" },
            library.strandedness.name(),
            library.treatment.name(),
        ))
    }
}

/// A rate in percent with one decimal: 0.178 gives `17.8 %`.
fn percent(sites: Sites) -> String {
    format!("{:.1} %", 100.0 * sites.rate().unwrap_or(0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `rate` of `n` sites, rounded to whole sites.
    fn sites(rate: f64, n: u64) -> Sites {
        Sites {
            sites: n,
            changed: (rate * n as f64).round() as u64,
        }
    }

    /// Sites in the tens of thousands, the low end of real libraries.
    const N: u64 = 20_000;

    fn treatment(p0: f64, p1: f64, b: f64, c0: f64) -> Option<Treatment> {
        treatment_of(sites(p0, N), sites(p1, N), sites(b, N), sites(c0, N))
    }

    fn strandedness(
        c_to_t: f64,
        g_to_a: f64,
        cpg_c_to_t: f64,
        cpg_g_to_a: f64,
    ) -> Option<Strandedness> {
        strandedness_of(
            (sites(c_to_t, N), sites(g_to_a, N)),
            (sites(cpg_c_to_t, N), sites(cpg_g_to_a, N)),
        )
        .0
    }

    /// The 5' rates that pmdshodh 0.4.2 lists for real libraries in its
    /// tests (p0, p1, background, CpG at the first base), with its calls.
    #[test]
    fn treatment_of_real_libraries() {
        use Treatment as T;
        for (name, [p0, p1, b, c0], expected) in [
            (
                "untreated ds BER11_NOuser",
                [0.181, 0.120, 0.033, 0.197],
                Some(T::None),
            ),
            (
                "untreated ss UKY001",
                [0.258, 0.149, 0.048, 0.194],
                Some(T::None),
            ),
            (
                "untreated ss wolf",
                [0.177, 0.107, 0.037, 0.206],
                Some(T::None),
            ),
            (
                "half ss I19359",
                [0.225, 0.0036, 0.0021, 0.297],
                Some(T::Half),
            ),
            (
                "full ds BER11_USER",
                [0.0019, 0.0018, 0.0015, 0.062],
                Some(T::Full),
            ),
            (
                "full ds Motala3",
                [0.0037, 0.0019, 0.0010, 0.197],
                Some(T::Full),
            ),
            ("JK2067", [0.0096, 0.0030, 0.0010, 0.0165], None),
            ("modern NA12878", [0.0012, 0.0013, 0.0016, 0.003], None),
        ] {
            assert_eq!(treatment(p0, p1, b, c0), expected, "{name}");
        }
        // Few sites: about 6,600 outside CpG at the first base and 535 at CpG.
        let few = treatment_of(
            sites(0.18, 6_600),
            sites(0.11, 6_600),
            sites(0.035, 33_000),
            sites(0.2, 535),
        );
        assert_eq!(few, Some(T::None));
    }

    /// The 3' rates that pmdshodh 0.4.2 lists for real libraries in its tests:
    /// the last base in any context, then the CpG at the end.
    #[test]
    fn strandedness_of_real_libraries() {
        use Strandedness::{Double, Single};
        let no_cpg = (0.0, 0.0);
        for (name, any, cpg, expected) in [
            ("ss UKY001", (0.178, 0.013), no_cpg, Some(Single)),
            ("ss I19359", (0.20, 0.004), no_cpg, Some(Single)),
            ("ds BER11_NOuser", (0.011, 0.126), no_cpg, Some(Double)),
            ("ds JK2067", (0.0037, 0.0129), no_cpg, Some(Double)),
            ("ds Motala3", (0.0021, 0.0138), no_cpg, Some(Double)),
            (
                "BER11_USER",
                (0.0023, 0.0047),
                (0.0097, 0.0426),
                Some(Double),
            ),
            ("NA12878", (0.0015, 0.0009), (0.0026, 0.0034), None),
        ] {
            assert_eq!(strandedness(any.0, any.1, cpg.0, cpg.1), expected, "{name}");
        }
        // The last base in any context makes no call on BER11_USER; the CpG
        // decides.
        assert_eq!(strandedness_test(sites(0.0023, N), sites(0.0047, N)), None);
        assert_eq!(
            strandedness_of(
                (sites(0.0023, N), sites(0.0047, N)),
                (sites(0.0097, N), sites(0.0426, N)),
            ),
            (Some(Double), true)
        );
    }

    #[test]
    fn strandedness_boundaries() {
        use Strandedness::{Double, Single};
        // So many sites that z is far above 5 and only the rates decide.
        let many = 1_000_000;
        let test = |x: f64, y: f64| strandedness_test(sites(x, many), sites(y, many));
        assert_eq!(test(0.0051, 0.0), Some(Single));
        assert_eq!(test(0.0049, 0.0), None);
        assert_eq!(test(0.0, 0.0051), Some(Double));
        assert_eq!(test(0.202, 0.1), Some(Single));
        assert_eq!(test(0.198, 0.1), None);
        assert_eq!(test(0.1, 0.202), Some(Double));
        assert_eq!(test(0.1, 0.198), None);
        // Rates that pass both cutoffs, on too few sites for z.
        let few = |n: u64| strandedness_test(sites(0.03, n), sites(0.01, n));
        assert_eq!(few(20_000), Some(Single));
        assert_eq!(few(1_000), None);
        // Each rate's variance is over its own sites: z is 4.72 here, and
        // 5.31 below; over the other side's sites it would be 14.3 and 4.81.
        assert_eq!(strandedness_test(sites(0.03, N), sites(0.01, 600)), None);
        assert_eq!(
            strandedness_test(sites(0.045, 1_000), sites(0.01, N)),
            Some(Single)
        );
        // Fewer than 500 sites on either side: no call, however clear.
        assert_eq!(strandedness_test(sites(0.5, 499), sites(0.0, many)), None);
        assert_eq!(strandedness_test(sites(0.5, many), sites(0.0, 499)), None);
        assert_eq!(
            strandedness_test(sites(0.5, 500), sites(0.0, 500)),
            Some(Single)
        );
        assert_eq!(strandedness_test(Sites::default(), Sites::default()), None);
        // Equal rates of 0: z is NaN.
        assert_eq!(strandedness_test(sites(0.0, many), sites(0.0, many)), None);
    }

    #[test]
    fn strandedness_tests_combine() {
        use Strandedness::{Double, Single};
        let single = (sites(0.2, N), sites(0.01, N));
        let double = (sites(0.01, N), sites(0.2, N));
        let neither = (sites(0.002, N), sites(0.002, N));
        assert_eq!(strandedness_of(single, neither), (Some(Single), false));
        assert_eq!(strandedness_of(single, single), (Some(Single), false));
        assert_eq!(strandedness_of(neither, double), (Some(Double), true));
        assert_eq!(strandedness_of(neither, neither), (None, false));
        assert_eq!(strandedness_of(single, double), (None, false));
        assert_eq!(strandedness_of(double, single), (None, false));
    }

    #[test]
    fn treatment_boundaries() {
        use Treatment as T;
        let t = |p0: f64, p1: f64, b: f64, c0: f64| {
            let many = 1_000_000;
            treatment_of(
                sites(p0, many),
                sites(p1, many),
                sites(b, many),
                sites(c0, many),
            )
        };
        // Excess at the first base: 0.041 is damage, 0.039 is not.
        assert_eq!(t(0.051, 0.03, 0.01, 0.05), Some(T::None));
        assert_eq!(t(0.049, 0.03, 0.01, 0.05), None);
        // The ratio of the excesses: 0.14 is half, 0.16 to 0.34 no call,
        // 0.36 untreated.
        assert_eq!(t(0.11, 0.024, 0.01, 0.1), Some(T::Half));
        assert_eq!(t(0.11, 0.026, 0.01, 0.1), None);
        assert_eq!(t(0.11, 0.044, 0.01, 0.1), None);
        assert_eq!(t(0.11, 0.046, 0.01, 0.1), Some(T::None));
        // Full: an excess at the first base of 0.019 passes, 0.021 not.
        assert_eq!(t(0.02, 0.0, 0.001, 0.1), Some(T::Full));
        assert_eq!(t(0.022, 0.0, 0.001, 0.1), None);
        // CpG above the rest by 0.021 passes, by 0.019 not; and at least
        // three times as high.
        assert_eq!(t(0.005, 0.005, 0.005, 0.026), Some(T::Full));
        assert_eq!(t(0.005, 0.005, 0.005, 0.024), None);
        assert_eq!(t(0.015, 0.015, 0.015, 0.046), Some(T::Full));
        assert_eq!(t(0.015, 0.015, 0.015, 0.044), None);
        // Little damage alone is not full.
        assert_eq!(t(0.001, 0.001, 0.001, 0.001), None);
    }

    #[test]
    fn treatment_needs_sites() {
        use Treatment as T;
        let half = |n0: u64, n1: u64, nb: u64| {
            treatment_of(
                sites(0.225, n0),
                sites(0.0036, n1),
                sites(0.0021, nb),
                sites(0.297, 0),
            )
        };
        assert_eq!(half(N, N, N), Some(T::Half), "no CpG needed for half");
        assert_eq!(half(499, N, N), None);
        assert_eq!(half(N, 499, N), None);
        assert_eq!(half(N, N, 499), None);
        assert_eq!(half(N, N, 0), None);
        let full = |cpg: u64| {
            treatment_of(
                sites(0.0037, N),
                sites(0.0019, N),
                sites(0.001, N),
                sites(0.197, cpg),
            )
        };
        assert_eq!(full(500), Some(T::Full));
        assert_eq!(full(499), None);
        // CpG over the rest with z under 5.
        assert_eq!(
            treatment_of(
                sites(0.01, 600),
                sites(0.01, N),
                sites(0.01, N),
                sites(0.04, 600)
            ),
            None
        );
    }

    /// Adds `n` columns of `reference` under `read` on each strand.
    fn add(
        counts: &mut Counts,
        end: End,
        position: u32,
        (reference, read): (Symbol, Symbol),
        context: Context,
        n: u64,
    ) {
        for strand in [Strand::Forward, Strand::Reverse] {
            counts.add_n(end, strand, position, reference, read, context, n);
        }
    }

    #[test]
    fn sites_come_from_the_right_cells() {
        use Symbol::{A, C, G, T};
        let mut counts = Counts::new(25);
        // Each kind of site with a count of its own, and the cells beside
        // them that must not be taken.
        add(&mut counts, End::Five, 0, (C, C), Context::NonCpG, 1);
        add(&mut counts, End::Five, 0, (C, T), Context::NonCpG, 2);
        add(&mut counts, End::Five, 0, (C, A), Context::NonCpG, 4);
        add(&mut counts, End::Five, 0, (C, T), Context::Unknown, 1_000);
        add(
            &mut counts,
            End::Five,
            0,
            (C, Symbol::Other),
            Context::NonCpG,
            1_000,
        );
        add(
            &mut counts,
            End::Five,
            0,
            (C, Symbol::Gap),
            Context::NonCpG,
            1_000,
        );
        add(&mut counts, End::Five, 0, (C, C), Context::CpG, 8);
        add(&mut counts, End::Five, 0, (C, T), Context::CpG, 16);
        add(&mut counts, End::Five, 1, (C, G), Context::NonCpG, 32);
        add(&mut counts, End::Five, 1, (C, T), Context::NonCpG, 64);
        add(&mut counts, End::Five, 1, (C, T), Context::CpG, 1_000);
        add(&mut counts, End::Five, 19, (C, T), Context::NonCpG, 1_000);
        add(&mut counts, End::Five, 20, (C, T), Context::NonCpG, 128);
        add(&mut counts, End::Five, 24, (C, C), Context::NonCpG, 256);
        add(&mut counts, End::Five, 2, (G, A), Context::NonCpG, 1_000);
        add(&mut counts, End::Three, 0, (C, T), Context::CpG, 512);
        add(&mut counts, End::Three, 0, (C, T), Context::NonCpG, 1_024);
        add(&mut counts, End::Three, 0, (C, C), Context::Unknown, 2_048);
        add(&mut counts, End::Three, 0, (G, A), Context::CpG, 4_096);
        add(&mut counts, End::Three, 0, (G, G), Context::NonCpG, 8_192);
        add(&mut counts, End::Three, 1, (C, T), Context::CpG, 16_384);
        add(
            &mut counts,
            End::Three,
            1,
            (C, C),
            Context::NonCpG,
            1_000_000,
        );
        add(&mut counts, End::Three, 1, (G, A), Context::CpG, 1_000_000);
        let pattern = PatternCounts::of(&counts);
        let both = |sites: u64, changed: u64| Sites {
            sites: 2 * sites,
            changed: 2 * changed,
        };
        assert_eq!(pattern.five_first, both(7, 2));
        assert_eq!(pattern.five_first_cpg, both(24, 16));
        assert_eq!(pattern.five_second, both(96, 64));
        assert_eq!(pattern.five_background, both(384, 128));
        assert_eq!(pattern.three_c_to_t, both(512 + 1_024 + 2_048, 512 + 1_024));
        assert_eq!(pattern.three_g_to_a, both(4_096 + 8_192, 4_096));
        assert_eq!(pattern.three_cpg_c_to_t, both(16_384, 16_384));
        assert_eq!(pattern.three_cpg_g_to_a, both(4_096, 4_096));
    }

    #[test]
    fn a_short_window_has_no_background() {
        use Symbol::{C, T};
        let mut counts = Counts::new(24);
        for position in 0..24 {
            add(
                &mut counts,
                End::Five,
                position,
                (C, T),
                Context::NonCpG,
                1_000,
            );
        }
        let pattern = Pattern::of(&counts);
        assert_eq!(pattern.counts.five_background, Sites::default());
        assert_eq!(pattern.treatment, None);
        let mut counts = Counts::new(23);
        add(&mut counts, End::Five, 20, (C, T), Context::NonCpG, 1_000);
        assert_eq!(PatternCounts::of(&counts).five_background, Sites::default());
    }

    /// A tensor with the rates of an untreated single-stranded library (UKY001).
    fn single_stranded() -> Counts {
        use Symbol::{A, C, G, T};
        let mut counts = Counts::new(25);
        let mut rate = |end, position, (reference, read), context, rate: f64| {
            let n = 10_000;
            let changed = (rate * n as f64).round() as u64;
            add(
                &mut counts,
                end,
                position,
                (reference, read),
                context,
                changed,
            );
            add(
                &mut counts,
                end,
                position,
                (reference, reference),
                context,
                n - changed,
            );
        };
        rate(End::Three, 0, (C, T), Context::NonCpG, 0.178);
        rate(End::Three, 0, (G, A), Context::NonCpG, 0.013);
        rate(End::Five, 0, (C, T), Context::NonCpG, 0.258);
        rate(End::Five, 1, (C, T), Context::NonCpG, 0.149);
        for position in BACKGROUND {
            rate(End::Five, position, (C, T), Context::NonCpG, 0.048);
        }
        rate(End::Five, 0, (C, T), Context::CpG, 0.194);
        counts
    }

    #[test]
    fn disagreements_are_explained() {
        let pattern = Pattern::of(&single_stranded());
        assert_eq!(pattern.strandedness, Some(Strandedness::Single));
        assert!(!pattern.by_cpg);
        assert_eq!(pattern.treatment, Some(Treatment::None));
        let counted_as = |strandedness, treatment| Library {
            strandedness,
            treatment,
        };
        let double = counted_as(Strandedness::Double, Treatment::None);
        assert_eq!(pattern.strandedness_agrees(double), Some(false));
        assert_eq!(pattern.treatment_agrees(double), Some(true));
        assert!(pattern.disagrees(double));
        assert_eq!(
            pattern.disagreements(double),
            [
                "at the 3′ end the reads show C>T (17.8 %) more often than G>A (1.3 %), as \
              single-stranded libraries do; they were counted as --library ds"
            ]
        );
        let single = counted_as(Strandedness::Single, Treatment::None);
        assert!(!pattern.disagrees(single));
        assert!(pattern.disagreements(single).is_empty());
        assert_eq!(
            pattern.disagreements(counted_as(Strandedness::Single, Treatment::Full)),
            [
                "outside CpG context the reads show C>T at 25.8 % of the first 5′ bases and at \
              14.9 % of the second, as untreated libraries do; they were counted as \
              --treatment full"
            ]
        );
        // Nothing to call: nothing disagrees.
        let none = Pattern::default();
        assert_eq!(none.strandedness_agrees(double), None);
        assert_eq!(none.treatment_agrees(double), None);
        assert!(!none.disagrees(double));
    }

    #[test]
    fn disagreements_of_other_calls() {
        let library = Library::default();
        let mut pattern = Pattern {
            counts: PatternCounts {
                three_cpg_c_to_t: sites(0.4, N),
                three_cpg_g_to_a: sites(0.01, N),
                five_first: sites(0.2, N),
                five_second: sites(0.003, N),
                five_first_cpg: sites(0.3, N),
                ..PatternCounts::default()
            },
            strandedness: Some(Strandedness::Single),
            by_cpg: true,
            treatment: Some(Treatment::Half),
        };
        assert_eq!(
            pattern.disagreements(library),
            [
                "at a CpG at the 3′ end the reads show C>T (40.0 %) more often than G>A (1.0 %), \
                 as single-stranded libraries do; they were counted as --library ds",
                "outside CpG context the reads show C>T at 20.0 % of the first 5′ bases but at \
                 0.3 % of the second, as after UDG-half treatment; they were counted as \
                 --treatment none",
            ]
        );
        pattern.treatment = Some(Treatment::Full);
        pattern.strandedness = Some(Strandedness::Double);
        let single = Library {
            strandedness: Strandedness::Single,
            treatment: Treatment::Half,
        };
        assert_eq!(
            pattern.disagreements(single),
            [
                "at a CpG at the 3′ end the reads show G>A (1.0 %) more often than C>T (40.0 %), \
                 as double-stranded libraries do; they were counted as --library ss",
                "at the first 5′ base the reads show C>T at 30.0 % of Cs in CpG context but at \
                 20.0 % of the others, as after full UDG treatment; they were counted as \
                 --treatment half",
            ]
        );
    }

    fn named(names: &[&str]) -> PatternCheck {
        PatternCheck {
            all: Pattern::default(),
            groups: names
                .iter()
                .map(|&name| (name.to_owned(), Pattern::default()))
                .collect(),
        }
    }

    #[test]
    fn the_note_names_the_groups() {
        let library = Library {
            strandedness: Strandedness::Single,
            treatment: Treatment::Half,
        };
        assert_eq!(named(&[]).groups_note(library), None);
        assert_eq!(
            named(&["lib1"]).groups_note(library).as_deref(),
            Some(
                "the damage of 1 group of the tables shows another kind of library than \
                 --library ss --treatment half: lib1 (strata[].pattern in damageprofiler-rs.json)"
            )
        );
        let ten: Vec<String> = (1..=10).map(|n| format!("g{n}")).collect();
        let ten: Vec<&str> = ten.iter().map(String::as_str).collect();
        assert_eq!(
            named(&ten).groups_note(Library::default()).as_deref(),
            Some(
                "the damage of 10 groups of the tables shows another kind of library than \
                 --library ds --treatment none: g1, g2, g3, g4, g5, g6, g7, g8, g9, g10 \
                 (strata[].pattern in damageprofiler-rs.json)"
            )
        );
        let mut twelve = ten.clone();
        twelve.extend(["g11", "g12"]);
        assert_eq!(
            named(&twelve).groups_note(Library::default()).as_deref(),
            Some(
                "the damage of 12 groups of the tables shows another kind of library than \
                 --library ds --treatment none: g1, g2, g3, g4, g5, g6, g7, g8, g9, g10 and 2 \
                 more (strata[].pattern in damageprofiler-rs.json)"
            )
        );
    }
}
