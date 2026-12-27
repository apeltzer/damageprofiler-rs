//! The summary file `damageprofiler-rs.json` read back, so that `report` can
//! draw the plots and the report of a run without its input.
//!
//! The counters of all reads and of each group are rebuilt from `counts`,
//! `lengths` and `edit_distance`, which hold whole numbers; the curves and
//! the summary of the lengths, which follow from them, are not read. A file
//! of format 1.0 or of a later 1.x is read, and keys that 1.0 does not have
//! are passed over.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use serde_json::value::RawValue;
use serde_json::{Map, Value};

use super::report::{Group, Page};
use super::{PlotOptions, SkipReason, contexts, plot_files};
use crate::counts::{End, Symbol};
use crate::filter::{FLAGS, REASONS, ReadFilter, Reason};
use crate::grouping::{ALL, By, Key};
use crate::library::{Library, Strandedness, Treatment};
use crate::pairs::Pairs;
use crate::record::Strand;
use crate::sampling::Subsample;
use crate::tally::{TENTHS_OF_ALL, Tally};

/// What is wrong with a summary file.
#[derive(Debug, thiserror::Error)]
pub enum SummaryError {
    /// The text is not JSON.
    #[error("not JSON: {0}")]
    NotJson(#[from] serde_json::Error),
    /// The file is JSON, but not a summary file of `profile`.
    #[error("not a summary file of damageprofiler-rs profile: {0}")]
    NotASummary(String),
    /// A format version that this program cannot read.
    #[error("format version {0}; this program reads format 1")]
    Version(String),
    /// A value is missing or does not fit.
    #[error("{0}")]
    Malformed(String),
}

type Result<T> = std::result::Result<T, SummaryError>;

/// A value that does not fit, with where it is: a path such as
/// `strata[2].counts`, empty for the whole file.
fn wrong(path: &str, what: &str) -> SummaryError {
    if path.is_empty() {
        SummaryError::Malformed(what.to_owned())
    } else {
        SummaryError::Malformed(format!("{path}: {what}"))
    }
}

/// A whole number from 0 up.
fn whole(value: &Value, path: &str) -> Result<u64> {
    value
        .as_u64()
        .ok_or_else(|| wrong(path, "not a whole number from 0 up"))
}

/// A list.
fn list<'a>(value: &'a Value, path: &str) -> Result<&'a [Value]> {
    value
        .as_array()
        .map(Vec::as_slice)
        .ok_or_else(|| wrong(path, "not a list"))
}

/// The field `key` of `object`, which is at `path`, and where it is.
fn field<'a>(object: &'a Value, path: &str, key: &str) -> Result<(&'a Value, String)> {
    let value = object
        .as_object()
        .ok_or_else(|| wrong(path, "not an object"))?
        .get(key)
        .ok_or_else(|| wrong(path, &format!("has no {key}")))?;
    let at = if path.is_empty() {
        key.to_owned()
    } else {
        format!("{path}.{key}")
    };
    Ok((value, at))
}

/// The whole number `key` of `object`.
fn number(object: &Value, path: &str, key: &str) -> Result<u64> {
    let (value, at) = field(object, path, key)?;
    whole(value, &at)
}

/// The string `key` of `object`.
fn string<'a>(object: &'a Value, path: &str, key: &str) -> Result<&'a str> {
    let (value, at) = field(object, path, key)?;
    value.as_str().ok_or_else(|| wrong(&at, "not a string"))
}

/// The flags named in the list `key` of the settings, if it is there.
fn flags(settings: &Value, path: &str, key: &str) -> Result<Option<u16>> {
    if settings.get(key).is_none() {
        return Ok(None);
    }
    let (names, at) = field(settings, path, key)?;
    let mut bits = 0;
    for (index, name) in list(names, &at)?.iter().enumerate() {
        let at = format!("{at}[{index}]");
        let name = name.as_str().ok_or_else(|| wrong(&at, "not a string"))?;
        let (_, bit, _) = FLAGS
            .iter()
            .find(|(ours, _, _)| *ours == name)
            .ok_or_else(|| wrong(&at, &format!("{name:?} is not a flag")))?;
        bits |= bit;
    }
    Ok(Some(bits))
}

/// The filter of the settings. Format 1.0 has none of its keys but the
/// excluded flags, which are then those of [`ReadFilter::DEFAULT`]; a key
/// that is not there has its default.
fn read_filter(settings: &Value, path: &str) -> Result<ReadFilter> {
    let mut filter = ReadFilter::DEFAULT;
    if settings.get("required_flags").is_none() {
        return Ok(filter);
    }
    if let Some(bits) = flags(settings, path, "excluded_flags")? {
        filter.excluded_flags = bits;
    }
    if let Some(bits) = flags(settings, path, "required_flags")? {
        filter.required_flags = bits;
    }
    let optional = |key: &str| -> Result<Option<(&Value, String)>> {
        match settings.get(key) {
            None => Ok(None),
            Some(_) => field(settings, path, key).map(Some),
        }
    };
    if let Some((value, at)) = optional("min_mapping_quality")? {
        filter.min_mapping_quality =
            u8::try_from(whole(value, &at)?).map_err(|_| wrong(&at, "above 255"))?;
    }
    if let Some((value, at)) = optional("only_merged")? {
        filter.only_merged = value
            .as_bool()
            .ok_or_else(|| wrong(&at, "not true or false"))?;
    }
    if let Some((value, at)) = optional("min_length")? {
        filter.min_length = if value.is_null() {
            None
        } else {
            Some(small(value, &at)?)
        };
    }
    if let Some((value, at)) = optional("max_length")? {
        filter.max_length = if value.is_null() {
            None
        } else {
            Some(small(value, &at)?)
        };
    }
    if let Some((value, at)) = optional("min_base_quality")? {
        filter.min_base_quality =
            u8::try_from(whole(value, &at)?).map_err(|_| wrong(&at, "above 255"))?;
    }
    if filter.excluded_flags & crate::record::Flags::UNMAPPED == 0 {
        return Err(wrong(
            &format!("{path}.excluded_flags"),
            "without unmapped, which are always left out",
        ));
    }
    filter
        .checked()
        .map_err(|error| wrong(path, &error.to_string()))
}

/// The kind of library of the settings. Formats before 1.3 have none, and
/// were counted for the default; a name that this version does not know is
/// an error, because the damage of the report would be the wrong one.
fn library(settings: &Value, path: &str) -> Result<Library> {
    let mut library = Library::default();
    if settings.get("library").is_some() {
        let name = string(settings, path, "library")?;
        library.strandedness = Strandedness::from_name(name).ok_or_else(|| {
            wrong(
                &format!("{path}.library"),
                &format!("{name:?} is not a kind of library"),
            )
        })?;
    }
    if settings.get("treatment").is_some() {
        let name = string(settings, path, "treatment")?;
        library.treatment = Treatment::from_name(name).ok_or_else(|| {
            wrong(
                &format!("{path}.treatment"),
                &format!("{name:?} is not a treatment"),
            )
        })?;
    }
    Ok(library)
}

/// A length or an edit distance.
fn small(value: &Value, path: &str) -> Result<u32> {
    u32::try_from(whole(value, path)?).map_err(|_| wrong(path, "too large"))
}

/// An identity in percent with at most one decimal, from 0 to 100, in
/// tenths of a percent.
fn tenths(value: &Value, path: &str) -> Result<u32> {
    let percent = value.as_f64().ok_or_else(|| wrong(path, "not a number"))?;
    let tenths = (percent * 10.0).round();
    if (percent * 10.0 - tenths).abs() > 1e-6 || !(0.0..=1000.0).contains(&tenths) {
        return Err(wrong(
            path,
            &format!("{percent} is not a percent with at most one decimal"),
        ));
    }
    // A whole number from 0 to 1000.
    Ok(tenths as u32)
}

/// A histogram from `[value, count]` pairs, smallest value first, each count
/// at least 1.
fn histogram(value: &Value, path: &str) -> Result<crate::histogram::Histogram> {
    histogram_of(value, path, small)
}

/// A histogram from `[value, count]` pairs whose values `of` reads.
fn histogram_of(
    value: &Value,
    path: &str,
    of: fn(&Value, &str) -> Result<u32>,
) -> Result<crate::histogram::Histogram> {
    let pairs = list(value, path)?;
    let mut histogram = crate::histogram::Histogram::new();
    let mut last: Option<u32> = None;
    for (index, pair) in pairs.iter().enumerate() {
        let at = format!("{path}[{index}]");
        let [value, count] = pair
            .as_array()
            .map(Vec::as_slice)
            .and_then(|pair| <&[Value; 2]>::try_from(pair).ok())
            .ok_or_else(|| wrong(&at, "not a pair of numbers"))?;
        let of = of(value, &at)?;
        let count = whole(count, &at)?;
        if count == 0 {
            return Err(wrong(&at, "a count of 0"));
        }
        if last.is_some_and(|last| last >= of) {
            return Err(wrong(&at, "not after the value before it"));
        }
        last = Some(of);
        histogram.add_n(of, count);
    }
    Ok(histogram)
}

/// The symbol a character of `counts` stands for.
fn symbol(text: &str, path: &str) -> Result<Symbol> {
    Symbol::ALL
        .into_iter()
        .find(|symbol| text.len() == 1 && text.starts_with(symbol.to_char()))
        .ok_or_else(|| wrong(path, &format!("{text:?} is not one of A, C, G, T, N and -")))
}

/// The counters of one entry of `strata`, which counted `window` positions.
fn tally_of(entry: &Value, window: u32, every_length: bool, path: &str) -> Result<Tally> {
    let mut tally = Tally::native(window);
    tally.reads = number(entry, path, "reads")?;
    let (lengths, at) = field(entry, path, "lengths")?;
    for (strand, name) in [(Strand::Forward, "+"), (Strand::Reverse, "-")] {
        let (pairs, at) = field(lengths, &at, name)?;
        tally.lengths[strand as usize] = histogram(pairs, &at)?;
    }
    let (distances, at) = field(entry, path, "edit_distance")?;
    tally.edit_distances = histogram(distances, &at)?;
    // The reads on each strand, and of those the molecules whose length is
    // known: every read if `every_length`, as before format 1.6 and in any
    // run without reads of pairs counted as the ends of their fragments;
    // otherwise not those of the last reads and of first reads without one.
    tally.strands = [
        number(entry, path, "reads_forward")?,
        number(entry, path, "reads_reverse")?,
    ];
    let [forward, reverse] = tally.strands;
    if forward.checked_add(reverse) != Some(tally.reads) {
        return Err(wrong(
            path,
            &format!(
                "{} reads, but {forward} on the forward and {reverse} on the reverse strand",
                tally.reads
            ),
        ));
    }
    for (strand, name) in [(Strand::Forward, "forward"), (Strand::Reverse, "reverse")] {
        let (reads, lengths) = (
            tally.strands[strand as usize],
            tally.lengths(strand).total(),
        );
        if lengths > reads || (every_length && lengths != reads) {
            return Err(wrong(
                path,
                &format!("{reads} reads on the {name} strand, but lengths of {lengths}"),
            ));
        }
    }
    if tally.edit_distances.total() != tally.reads {
        return Err(wrong(
            path,
            &format!(
                "{} reads, but edit distances of {}",
                tally.reads,
                tally.edit_distances.total()
            ),
        ));
    }
    // From format 1.5 on. A read without aligned, inserted or deleted bases
    // has no identity.
    if entry.get("identity").is_some() {
        let (identities, at) = field(entry, path, "identity")?;
        for (tenths, count) in histogram_of(identities, &at, tenths)?.iter() {
            tally.divergences.add_n(TENTHS_OF_ALL - tenths, count);
        }
        if tally.divergences.total() > tally.reads {
            return Err(wrong(
                path,
                &format!(
                    "{} reads, but identities of {}",
                    tally.reads,
                    tally.divergences.total()
                ),
            ));
        }
    }

    let (entries, at) = field(entry, path, "counts")?;
    let mut seen = BTreeSet::new();
    for (index, counted) in list(entries, &at)?.iter().enumerate() {
        let at = format!("{at}[{index}]");
        let end = match string(counted, &at, "end")? {
            "5p" => End::Five,
            "3p" => End::Three,
            other => return Err(wrong(&at, &format!("end {other:?} is not 5p or 3p"))),
        };
        let strand = match string(counted, &at, "strand")? {
            "+" => Strand::Forward,
            "-" => Strand::Reverse,
            other => return Err(wrong(&at, &format!("strand {other:?} is not + or -"))),
        };
        let reference = symbol(string(counted, &at, "reference")?, &at)?;
        let read = symbol(string(counted, &at, "read")?, &at)?;
        let named = string(counted, &at, "context")?;
        let context = contexts(reference)
            .iter()
            .find(|(_, name)| *name == named)
            .map(|&(context, _)| context)
            .ok_or_else(|| {
                wrong(
                    &at,
                    &format!(
                        "context {named:?} does not go with reference {}",
                        reference.to_char()
                    ),
                )
            })?;
        if !seen.insert((end as u8, strand as u8, reference, read, named)) {
            return Err(wrong(&at, "a second entry of the same kind"));
        }
        let (along, at) = field(counted, &at, "counts")?;
        let along = list(along, &at)?;
        if along.len() != window as usize {
            return Err(wrong(
                &at,
                &format!("{} counts, for a window of {window}", along.len()),
            ));
        }
        for (position, count) in along.iter().enumerate() {
            let count = whole(count, &format!("{at}[{position}]"))?;
            tally.counts.add_n(
                end,
                strand,
                position as u32,
                reference,
                read,
                context,
                count,
            );
        }
    }
    Ok(tally)
}

/// A group of the file as it is kept: the text of its entry, which is parsed
/// when the group is drawn, one group at a time.
#[derive(Clone, Debug)]
struct KeptGroup<'a> {
    name: String,
    values: Vec<String>,
    reads: u64,
    entry: &'a RawValue,
}

/// An entry of `strata` parsed.
fn parsed(entry: &RawValue, path: &str) -> Result<Value> {
    serde_json::from_str(entry.get()).map_err(|error| wrong(path, &error.to_string()))
}

/// A summary file of `profile`, read back. It keeps the text of the groups,
/// not their counters, which would take tens of kilobytes each.
#[derive(Clone, Debug)]
pub struct SummaryFile<'a> {
    version: String,
    input: String,
    reference: Option<String>,
    window: u32,
    by: By,
    min_reads_per_stratum: u64,
    strata_counted: u64,
    records: u64,
    stopped_at_max_reads: bool,
    not_sampled: u64,
    filter: ReadFilter,
    filtered: [u64; REASONS],
    skipped: [u64; 3],
    md_replaced: u64,
    md_differs: u64,
    subsample: Option<Subsample>,
    max_reads: Option<u64>,
    references: Option<Vec<String>>,
    regions: Option<(Option<String>, u64, u64)>,
    library: Library,
    /// How the reads of pairs were counted; [`Pairs::Reads`] before format
    /// 1.6.
    pairs: Pairs,
    /// The first and the last reads of pairs counted as one end of their
    /// fragment.
    mates: [u64; 2],
    /// The file of `--mask-bed`, its stretches and positions; from format
    /// 1.7 on.
    mask: Option<(Option<String>, u64, u64)>,
    /// Reads used with a masked reference base under them.
    masked: u64,
    /// Whether the entries have the identities of the reads, from format
    /// 1.5 on.
    identities: bool,
    /// The bases A, C, G and T of the reference sequences with reads; from
    /// format 1.2 on, and only of a run with a reference.
    composition: Option<[u64; 4]>,
    all: Tally,
    groups: Vec<KeptGroup<'a>>,
}

impl<'a> SummaryFile<'a> {
    /// Reads the text of a summary file. Every entry of `strata` is checked
    /// here, so that drawing cannot fail.
    ///
    /// # Errors
    ///
    /// [`SummaryError::Version`] for a format other than 1.x, and the other
    /// variants for a file that is not JSON, not a summary file of `profile`,
    /// or one with a value that is missing or does not fit.
    pub fn read(content: &'a str) -> Result<Self> {
        // The groups stay text until they are needed; the rest is parsed.
        let top: BTreeMap<String, &'a RawValue> =
            serde_json::from_str(content).map_err(|error| {
                if error.is_data() {
                    SummaryError::NotASummary("not a JSON object".to_owned())
                } else {
                    SummaryError::NotJson(error)
                }
            })?;
        let mut fields = Map::new();
        for (key, value) in &top {
            if key != "strata" {
                fields.insert(key.clone(), serde_json::from_str(value.get())?);
            }
        }
        let document = Value::Object(fields);
        let root = "";
        match document.get("tool_name").and_then(Value::as_str) {
            Some("damageprofiler-rs") => {}
            Some(other) => {
                return Err(SummaryError::NotASummary(format!(
                    "it was written by {other}"
                )));
            }
            None => {
                return Err(SummaryError::NotASummary("it has no tool_name".to_owned()));
            }
        }
        let format = string(&document, root, "format_version")?;
        let major = format.split('.').next().unwrap_or_default();
        if major != "1" {
            return Err(SummaryError::Version(format.to_owned()));
        }

        let (settings, settings_at) = field(&document, root, "settings")?;
        let settings_at = settings_at.as_str();
        let command = string(settings, settings_at, "command")?;
        if command != "profile" {
            return Err(SummaryError::NotASummary(format!(
                "it was written by the command {command}"
            )));
        }
        let window = number(settings, settings_at, "window")?;
        let window = u32::try_from(window)
            .ok()
            .filter(|window| (1..=10_000).contains(window))
            .ok_or_else(|| wrong(&format!("{settings_at}.window"), "not from 1 to 10000"))?;
        let (by_list, by_at) = field(settings, settings_at, "by")?;
        let mut keys = Vec::new();
        for (index, key) in list(by_list, &by_at)?.iter().enumerate() {
            let at = format!("{by_at}[{index}]");
            let column = key.as_str().ok_or_else(|| wrong(&at, "not a string"))?;
            let key = Key::ALL
                .into_iter()
                .find(|key| key.column() == column)
                .ok_or_else(|| wrong(&at, &format!("{column:?} is not a key of --by")))?;
            keys.push(key);
        }
        let by = By::new(keys).map_err(|error| wrong(&by_at, &error.to_string()))?;
        let min_reads_per_stratum = number(settings, settings_at, "min_reads_per_stratum")?;
        let filter = read_filter(settings, settings_at)?;
        let (fraction, fraction_at) = field(settings, settings_at, "subsample")?;
        let (seed, seed_at) = field(settings, settings_at, "seed")?;
        let subsample = match (fraction.as_f64(), seed.is_null()) {
            (None, true) if fraction.is_null() => None,
            (Some(fraction), false) => {
                let seed = whole(seed, &seed_at)?;
                Some(
                    Subsample::new(fraction, seed)
                        .map_err(|error| wrong(&fraction_at, &error.to_string()))?,
                )
            }
            _ => {
                return Err(wrong(
                    &fraction_at,
                    "a fraction with a seed, or null with null",
                ));
            }
        };
        let (most, most_at) = field(settings, settings_at, "max_reads")?;
        let max_reads = if most.is_null() {
            None
        } else {
            match whole(most, &most_at)? {
                0 => return Err(wrong(&most_at, "0")),
                most => Some(most),
            }
        };
        let (names, names_at) = field(settings, settings_at, "references")?;
        let references = match names {
            Value::Null => None,
            names => Some(
                list(names, &names_at)?
                    .iter()
                    .enumerate()
                    .map(|(index, name)| {
                        name.as_str()
                            .map(str::to_owned)
                            .ok_or_else(|| wrong(&format!("{names_at}[{index}]"), "not a string"))
                    })
                    .collect::<Result<Vec<_>>>()?,
            ),
        };
        let (regions, regions_at) = field(settings, settings_at, "regions")?;
        let regions = if regions.is_null() {
            None
        } else {
            let (file, file_at) = field(regions, &regions_at, "file")?;
            let file = match file {
                Value::Null => None,
                Value::String(file) => Some(file.clone()),
                _ => return Err(wrong(&file_at, "not a string or null")),
            };
            Some((
                file,
                number(regions, &regions_at, "regions")?,
                number(regions, &regions_at, "positions")?,
            ))
        };

        // From format 1.7 on.
        let mask = match settings.get("mask") {
            None | Some(Value::Null) => None,
            Some(mask) => {
                let mask_at = format!("{settings_at}.mask");
                let (file, file_at) = field(mask, &mask_at, "file")?;
                let file = match file {
                    Value::Null => None,
                    Value::String(file) => Some(file.clone()),
                    _ => return Err(wrong(&file_at, "not a string or null")),
                };
                Some((
                    file,
                    number(mask, &mask_at, "regions")?,
                    number(mask, &mask_at, "positions")?,
                ))
            }
        };

        let library = library(settings, settings_at)?;
        // From format 1.6 on; before, each read was a molecule of its own.
        let pairs = if settings.get("pairs").is_some() {
            let name = string(settings, settings_at, "pairs")?;
            Pairs::from_name(name).ok_or_else(|| {
                wrong(
                    &format!("{settings_at}.pairs"),
                    &format!("{name:?} is not a way to count pairs"),
                )
            })?
        } else {
            Pairs::Reads
        };

        let (reads, reads_at) = field(&document, root, "reads")?;
        let reads_at = reads_at.as_str();
        let records = number(reads, reads_at, "records")?;
        let (stopped, stopped_at) = field(reads, reads_at, "stopped_at_max_reads")?;
        let stopped_at_max_reads = stopped
            .as_bool()
            .ok_or_else(|| wrong(&stopped_at, "not true or false"))?;
        let not_sampled = number(reads, reads_at, "not_sampled")?;
        let used = number(reads, reads_at, "used")?;
        // The five reasons of format 1.0 are always there, the others from
        // format 1.1 on.
        let (reasons_left_out, left_out_at) = field(reads, reads_at, "filtered")?;
        let mut filtered = [0; REASONS];
        for (count, reason) in filtered.iter_mut().zip(Reason::ALL) {
            if reason.index() < 5 || reasons_left_out.get(reason.name()).is_some() {
                *count = number(reasons_left_out, &left_out_at, reason.name())?;
            }
        }
        let (reasons, reasons_at) = field(reads, reads_at, "skipped")?;
        let mut skipped = [0; 3];
        for (count, reason) in skipped.iter_mut().zip(SkipReason::ALL) {
            *count = number(reasons, &reasons_at, reason.name())?;
        }
        let md_replaced = number(reads, reads_at, "md_replaced_by_reference")?;
        // From format 1.4 on; before, a usable tag won over the reference.
        let md_differs = if reads.get("md_differs_from_reference").is_some() {
            number(reads, reads_at, "md_differs_from_reference")?
        } else {
            0
        };
        let mut mates = [0; 2];
        for (count, name) in mates.iter_mut().zip(["first_mates", "last_mates"]) {
            if reads.get(name).is_some() {
                *count = number(reads, reads_at, name)?;
            }
        }
        if pairs == Pairs::Reads && mates != [0, 0] {
            return Err(wrong(
                reads_at,
                &format!(
                    "{} reads of pairs counted as ends of fragments, but pairs counted as reads",
                    mates[0] + mates[1]
                ),
            ));
        }
        if mates[0].saturating_add(mates[1]) > used {
            return Err(wrong(
                reads_at,
                &format!(
                    "{} first and {} last reads of pairs, but {used} used",
                    mates[0], mates[1]
                ),
            ));
        }
        let masked = if reads.get("masked").is_some() {
            number(reads, reads_at, "masked")?
        } else {
            0
        };
        if masked > used || (mask.is_none() && masked > 0) {
            return Err(wrong(
                reads_at,
                &format!(
                    "{masked} reads with masked bases, of {used} used{}",
                    if mask.is_none() {
                        ", without a mask"
                    } else {
                        ""
                    }
                ),
            ));
        }
        let strata_counted = number(&document, root, "strata_counted")?;

        let strata_at = "strata";
        let strata: Vec<&'a RawValue> = match top.get(strata_at) {
            Some(strata) => serde_json::from_str(strata.get())
                .map_err(|error| wrong(strata_at, &error.to_string()))?,
            None => return Err(wrong(root, "has no strata")),
        };
        let Some((first, rest)) = strata.split_first() else {
            return Err(wrong(strata_at, "empty, without all reads"));
        };
        let first_at = format!("{strata_at}[0]");
        let first = parsed(first, &first_at)?;
        if string(&first, &first_at, "name")? != ALL || first.get("keys").is_some() {
            return Err(wrong(&first_at, "not all reads"));
        }
        let every_length = mates == [0, 0];
        let all = tally_of(&first, window, every_length, &first_at)?;
        let identities = first.get("identity").is_some();
        if all.reads != used {
            return Err(wrong(
                &first_at,
                &format!("{} reads, but {used} used", all.reads),
            ));
        }
        if rest.len() as u64 > strata_counted || (by.is_empty() && !rest.is_empty()) {
            return Err(wrong(
                strata_at,
                &format!(
                    "{} groups, of {strata_counted} counted by {} keys",
                    rest.len(),
                    by.keys().len()
                ),
            ));
        }
        let mut groups = Vec::with_capacity(rest.len());
        for (index, &text) in rest.iter().enumerate() {
            let at = format!("{strata_at}[{}]", index + 1);
            let entry = &parsed(text, &at)?;
            let name = string(entry, &at, "name")?.to_owned();
            let (named, keys_at) = field(entry, &at, "keys")?;
            let values = by
                .keys()
                .iter()
                .map(|key| string(named, &keys_at, key.column()).map(str::to_owned))
                .collect::<Result<Vec<_>>>()?;
            // Checked now, built again when it is drawn.
            let reads = tally_of(entry, window, every_length, &at)?.reads;
            groups.push(KeptGroup {
                name,
                values,
                reads,
                entry: text,
            });
        }

        let composition = match document.get("reference_composition") {
            None | Some(Value::Null) => None,
            Some(bases) => {
                let at = "reference_composition";
                let mut composition = [0; 4];
                for (count, base) in composition.iter_mut().zip(["A", "C", "G", "T"]) {
                    *count = number(bases, at, base)?;
                }
                Some(composition)
            }
        };
        let reference = match field(&document, root, "reference")? {
            (Value::Null, _) => None,
            (Value::String(reference), _) => Some(reference.clone()),
            (_, at) => return Err(wrong(&at, "not a string or null")),
        };
        Ok(Self {
            version: string(&document, root, "tool_version")?.to_owned(),
            input: string(&document, root, "input")?.to_owned(),
            reference,
            window,
            by,
            min_reads_per_stratum,
            strata_counted,
            records,
            stopped_at_max_reads,
            not_sampled,
            filter,
            filtered,
            skipped,
            md_replaced,
            md_differs,
            subsample,
            max_reads,
            references,
            regions,
            library,
            pairs,
            mates,
            mask,
            masked,
            identities,
            composition,
            all,
            groups,
        })
    }

    /// The version of the program that wrote the file.
    pub fn version(&self) -> &str {
        &self.version
    }

    /// The input of the run, as it was named on the command line.
    pub fn input(&self) -> &str {
        &self.input
    }

    /// Positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.window
    }

    /// The kind of library that the run was told.
    pub const fn library(&self) -> Library {
        self.library
    }

    /// How many `A`, `C`, `G` and `T` the reference sequences with reads have,
    /// if the run had a reference and the file says so.
    pub const fn reference_composition(&self) -> Option<[u64; 4]> {
        self.composition
    }

    /// The groups of `--by` that the tables hold, with their names and
    /// counters, which are built one group at a time.
    pub fn groups(&self) -> impl Iterator<Item = (&str, Tally)> {
        self.groups
            .iter()
            .map(|group| (group.name.as_str(), self.group_tally(group)))
    }

    /// The counters of a group.
    fn group_tally(&self, group: &KeptGroup<'_>) -> Tally {
        let entry = parsed(group.entry, "").expect("checked when the file was read");
        tally_of(&entry, self.window, self.mates == [0, 0], "")
            .expect("checked when the file was read")
    }

    /// The counters of all reads.
    pub const fn all(&self) -> &Tally {
        &self.all
    }

    /// The [`super::PLOTS`] of all reads, with their names, as
    /// [`super::ProfileReport::plots`] draws them; without `identity.svg` if
    /// the file has no identities, as files older than format 1.5.
    pub fn plots(&self, options: &PlotOptions) -> Vec<(&'static str, String)> {
        let mut plots = Vec::from(plot_files(&self.all, options));
        if !self.identities {
            plots.retain(|&(name, _)| name != super::PLOTS[3]);
        }
        plots
    }

    /// `report.html`, as [`super::ProfileReport::html`] writes it. If
    /// `drawn_by`, the version of the program that draws, is not the version
    /// that wrote the file, the page says so.
    pub fn html(&self, options: &PlotOptions, drawn_by: &str) -> String {
        let page = Page {
            version: &self.version,
            drawn_by: (drawn_by != self.version).then_some(drawn_by),
            input: &self.input,
            reference: self.reference.as_deref(),
            window: self.window,
            by: self.by.keys().iter().map(|key| key.name()).collect(),
            min_reads_per_stratum: self.min_reads_per_stratum,
            strata_counted: self.strata_counted,
            records: self.records,
            stopped_at_max_reads: self.stopped_at_max_reads,
            not_sampled: self.not_sampled,
            filter: self.filter,
            filtered: self.filtered,
            skipped: self.skipped,
            md_replaced: self.md_replaced,
            md_differs: self.md_differs,
            subsample: self.subsample,
            max_reads: self.max_reads,
            references: self
                .references
                .as_ref()
                .map(|names| names.iter().map(String::as_str).collect()),
            regions: self
                .regions
                .as_ref()
                .map(|(file, regions, positions)| (file.as_deref(), *regions, *positions)),
            library: self.library,
            pairs: self.pairs,
            mates: self.mates,
            mask: self
                .mask
                .as_ref()
                .map(|(file, regions, positions)| (file.as_deref(), *regions, *positions)),
            masked: self.masked,
            identities: self.identities,
            all: &self.all,
            groups: self
                .groups
                .iter()
                .map(|group| Group {
                    name: &group.name,
                    values: &group.values,
                    reads: group.reads,
                })
                .collect(),
        };
        page.html(options, |index| {
            Cow::Owned(self.group_tally(&self.groups[index]))
        })
    }
}
