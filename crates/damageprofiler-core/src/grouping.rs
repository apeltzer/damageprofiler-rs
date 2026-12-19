//! Which group of reads a record belongs to.
//!
//! `profile --by` takes a list of keys: the reference sequence a read is on,
//! and the sample, the library or the identifier of its read group. Reads
//! that agree in all of them form a stratum. A [`Stratifier`] turns a record
//! into the number of its stratum, which is all the counting needs, and turns
//! such a number back into the values and into the name that the output files
//! use.
//!
//! # Names
//!
//! The name of a stratum is its values in the order of the keys, joined by
//! `;`. A value that is not known, such as the library of a read without a
//! read group, is written `*`. So that no two strata can share a name and no
//! name can break a table, a few characters of a value are written as `%` and
//! two hexadecimal digits: `%` itself, `;`, tab, line feed and every other
//! control character, and a `*` that is the whole value. The one stratum name
//! with another meaning is `all`, the total; a value that reads `all` is
//! written `%61ll` when it is the whole name.

use std::collections::HashMap;
use std::fmt::Write as _;

use crate::record::Record;
use crate::source::Header;

/// Something reads can be grouped by.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Key {
    /// The reference sequence the read is aligned to.
    Reference,
    /// The sample of the read group, `@RG SM`.
    Sample,
    /// The library of the read group, `@RG LB`.
    Library,
    /// The identifier of the read group, `@RG ID`.
    ReadGroup,
}

impl Key {
    /// Every key, in the order the documentation lists them.
    pub const ALL: [Self; 4] = [
        Self::Reference,
        Self::Sample,
        Self::Library,
        Self::ReadGroup,
    ];

    /// The name of the key on the command line.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Reference => "reference",
            Self::Sample => "sample",
            Self::Library => "library",
            Self::ReadGroup => "read-group",
        }
    }

    /// The name of the key as a column of a table and in the summary file.
    pub const fn column(self) -> &'static str {
        match self {
            Self::Reference => "reference",
            Self::Sample => "sample",
            Self::Library => "library",
            Self::ReadGroup => "read_group",
        }
    }
}

/// The text is not a list of keys.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum InvalidBy {
    /// A name that is not a key.
    #[error(
        "`{0}` is not something reads can be grouped by; the keys are reference, sample, library and read-group"
    )]
    Unknown(String),
    /// A key that is given twice.
    #[error("`{0}` is given twice")]
    Twice(&'static str),
}

/// The keys reads are grouped by, in the order they were given. Without any,
/// all reads are one group.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct By(Vec<Key>);

impl By {
    /// No grouping.
    pub const NOTHING: Self = Self(Vec::new());

    /// The keys in the given order.
    pub fn new(keys: impl IntoIterator<Item = Key>) -> Result<Self, InvalidBy> {
        let mut by = Vec::new();
        for key in keys {
            if by.contains(&key) {
                return Err(InvalidBy::Twice(key.name()));
            }
            by.push(key);
        }
        Ok(Self(by))
    }

    /// Reads a list such as `reference,library`. An empty text is no grouping.
    pub fn parse(text: &str) -> Result<Self, InvalidBy> {
        let keys = text
            .split(',')
            .map(str::trim)
            .filter(|name| !name.is_empty())
            .map(|name| {
                Key::ALL
                    .into_iter()
                    .find(|key| key.name() == name)
                    .ok_or_else(|| InvalidBy::Unknown(name.to_owned()))
            })
            .collect::<Result<Vec<Key>, InvalidBy>>()?;
        Self::new(keys)
    }

    /// The keys in the given order.
    pub fn keys(&self) -> &[Key] {
        &self.0
    }

    /// Whether all reads are one group.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// In the number of a stratum: no reference sequence, or no read group whose
/// values are known.
const MISSING: u32 = u32::MAX;

/// Maps records to strata for one input and one list of keys.
#[derive(Clone, Debug)]
pub struct Stratifier {
    by: By,
    by_reference: bool,
    /// Names of the reference sequences, if reads are grouped by them.
    references: Vec<Vec<u8>>,
    /// For the identifier of each read group of the header, the number of its
    /// class; `None` if no key concerns read groups.
    class_of: Option<HashMap<Vec<u8>, u32>>,
    /// Per class, the values of the keys that concern read groups, in the
    /// order of the keys. Read groups with the same values are one class.
    classes: Vec<Vec<Option<Vec<u8>>>>,
}

impl Stratifier {
    /// A stratifier for an input with this header.
    pub fn new(header: &Header, by: &By) -> Self {
        let by_reference = by.keys().contains(&Key::Reference);
        let group_keys: Vec<Key> = by
            .keys()
            .iter()
            .copied()
            .filter(|key| *key != Key::Reference)
            .collect();
        let mut classes: Vec<Vec<Option<Vec<u8>>>> = Vec::new();
        let class_of = (!group_keys.is_empty()).then(|| {
            let mut class_of = HashMap::new();
            for group in &header.read_groups {
                let values: Vec<Option<Vec<u8>>> = group_keys
                    .iter()
                    .map(|key| match key {
                        Key::Sample => group.sample.clone(),
                        Key::Library => group.library.clone(),
                        Key::ReadGroup => Some(group.id.clone()),
                        Key::Reference => unreachable!("left out above"),
                    })
                    .collect();
                // A read group none of whose values is known is no different
                // from no read group: both are `*` in every key.
                let class = if values.iter().all(Option::is_none) {
                    MISSING
                } else {
                    let known = classes.iter().position(|known| *known == values);
                    known.unwrap_or_else(|| {
                        classes.push(values);
                        classes.len() - 1
                    }) as u32
                };
                // Of two groups with one identifier the first counts.
                class_of.entry(group.id.clone()).or_insert(class);
            }
            class_of
        });
        Self {
            by: by.clone(),
            by_reference,
            references: if by_reference {
                header
                    .references
                    .iter()
                    .map(|reference| reference.name.clone())
                    .collect()
            } else {
                Vec::new()
            },
            class_of,
            classes,
        }
    }

    /// The keys reads are grouped by.
    pub const fn by(&self) -> &By {
        &self.by
    }

    /// The number of the stratum of a record.
    #[inline]
    pub fn stratum(&self, record: &Record) -> u64 {
        let reference = if self.by_reference {
            record.reference_id.unwrap_or(MISSING)
        } else {
            0
        };
        let class = match &self.class_of {
            None => 0,
            Some(class_of) => record
                .read_group
                .as_deref()
                .and_then(|id| class_of.get(id))
                .copied()
                .unwrap_or(MISSING),
        };
        u64::from(reference) << 32 | u64::from(class)
    }

    /// What strata are sorted by for the output: the order of the header, the
    /// reference sequence first if `reference` is the first key, and what is
    /// not known last.
    pub fn rank(&self, stratum: u64) -> u64 {
        if self.by.keys().first() == Some(&Key::Reference) {
            stratum
        } else {
            stratum.rotate_left(32)
        }
    }

    /// The values of a stratum, one per key in the order of the keys; `None`
    /// for a value that is not known.
    pub fn values(&self, stratum: u64) -> Vec<Option<&[u8]>> {
        let (reference, class) = ((stratum >> 32) as u32, stratum as u32);
        let class = self.classes.get(class as usize);
        let mut of_group = 0;
        self.by
            .keys()
            .iter()
            .map(|key| {
                if *key == Key::Reference {
                    self.references.get(reference as usize).map(Vec::as_slice)
                } else {
                    let value = class.and_then(|values| values[of_group].as_deref());
                    of_group += 1;
                    value
                }
            })
            .collect()
    }

    /// The values of a stratum as the output files write them.
    pub fn written_values(&self, stratum: u64) -> Vec<String> {
        self.values(stratum).into_iter().map(written).collect()
    }

    /// The name of a stratum in the output files.
    pub fn name(&self, stratum: u64) -> String {
        name_of(&self.written_values(stratum))
    }
}

/// The name of the stratum that holds every read.
pub const ALL: &str = "all";

/// A value as the output files write it; see the [module](self).
pub fn written(value: Option<&[u8]>) -> String {
    let Some(value) = value else {
        return "*".to_owned();
    };
    if value == b"*" {
        return "%2A".to_owned();
    }
    let mut text = String::with_capacity(value.len());
    // Bytes that are not UTF-8 are escaped one by one: a replacement
    // character would make different values look the same.
    for chunk in value.utf8_chunks() {
        for c in chunk.valid().chars() {
            if c == '%' || c == ';' || c.is_control() {
                let mut bytes = [0; 4];
                for byte in c.encode_utf8(&mut bytes).bytes() {
                    let _ = write!(text, "%{byte:02X}");
                }
            } else {
                text.push(c);
            }
        }
        for byte in chunk.invalid() {
            let _ = write!(text, "%{byte:02X}");
        }
    }
    text
}

/// The name of a stratum with these written values.
pub fn name_of(written_values: &[String]) -> String {
    let name = written_values.join(";");
    if name == ALL {
        "%61ll".to_owned()
    } else {
        name
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::source::{ReadGroupInfo, ReferenceInfo};

    fn header() -> Header {
        let group = |id: &str, sample: Option<&str>, library: Option<&str>| ReadGroupInfo {
            id: id.as_bytes().to_vec(),
            sample: sample.map(|text| text.as_bytes().to_vec()),
            library: library.map(|text| text.as_bytes().to_vec()),
        };
        Header {
            references: ["chr1", "chr2", "gi|9|ref|NC_1.1|"]
                .iter()
                .map(|name| ReferenceInfo {
                    name: name.as_bytes().to_vec(),
                    length: 1_000,
                })
                .collect(),
            read_groups: vec![
                group("lane1", Some("S1"), Some("LibA")),
                group("lane2", Some("S1"), Some("LibA")),
                group("lane3", Some("S1"), Some("LibB")),
                group("lane4", Some("S2"), None),
                group("lane5", None, Some("LibA")),
            ],
        }
    }

    fn record(reference: Option<u32>, group: Option<&str>) -> Record {
        Record {
            reference_id: reference,
            read_group: group.map(|id| id.as_bytes().to_vec()),
            ..Record::default()
        }
    }

    fn by(text: &str) -> By {
        By::parse(text).unwrap()
    }

    #[test]
    fn a_list_of_keys_is_read_in_its_order() {
        assert_eq!(by("").keys(), []);
        assert!(by("").is_empty());
        assert_eq!(by("reference").keys(), [Key::Reference]);
        assert_eq!(
            by("library, reference,read-group,sample").keys(),
            [Key::Library, Key::Reference, Key::ReadGroup, Key::Sample]
        );
        assert_eq!(
            By::parse("reference,libary"),
            Err(InvalidBy::Unknown("libary".to_owned()))
        );
        assert_eq!(
            By::parse("read_group").unwrap_err().to_string(),
            "`read_group` is not something reads can be grouped by; the keys are reference, sample, library and read-group"
        );
        assert_eq!(
            By::parse("sample,reference,sample"),
            Err(InvalidBy::Twice("sample"))
        );
        for key in Key::ALL {
            assert_eq!(by(key.name()).keys(), [key]);
        }
    }

    #[test]
    fn without_keys_every_read_is_in_one_stratum() {
        let stratifier = Stratifier::new(&header(), &By::NOTHING);
        for record in [record(None, None), record(Some(2), Some("lane3"))] {
            assert_eq!(stratifier.stratum(&record), 0);
        }
        assert!(stratifier.values(0).is_empty());
    }

    #[test]
    fn reads_are_told_apart_by_the_keys_and_by_nothing_else() {
        let header = header();
        let name = |keys: &str, reference, group| {
            let stratifier = Stratifier::new(&header, &by(keys));
            stratifier.name(stratifier.stratum(&record(reference, group)))
        };
        // The reference sequence alone: the read group does not matter.
        assert_eq!(name("reference", Some(0), None), "chr1");
        assert_eq!(name("reference", Some(0), Some("lane3")), "chr1");
        assert_eq!(
            name("reference", Some(2), Some("lane3")),
            "gi|9|ref|NC_1.1|"
        );
        assert_eq!(name("reference", None, Some("lane3")), "*");

        // The library: lanes of one library are one stratum.
        assert_eq!(name("library", Some(0), Some("lane1")), "LibA");
        assert_eq!(name("library", Some(1), Some("lane2")), "LibA");
        assert_eq!(name("library", Some(1), Some("lane3")), "LibB");
        // A read group without a library, a read without a read group, and a
        // read group the header does not have.
        for group in [Some("lane4"), None, Some("lane9")] {
            assert_eq!(name("library", Some(0), group), "*");
        }
        assert_eq!(name("sample", None, Some("lane4")), "S2");
        assert_eq!(name("read-group", None, Some("lane4")), "lane4");

        // Several keys, in the order given.
        assert_eq!(
            name("reference,library", Some(1), Some("lane3")),
            "chr2;LibB"
        );
        assert_eq!(
            name("library,reference", Some(1), Some("lane3")),
            "LibB;chr2"
        );
        assert_eq!(
            name("sample,reference,library", Some(1), Some("lane5")),
            "*;chr2;LibA"
        );
        assert_eq!(name("sample,library", None, None), "*;*");
        assert_eq!(name("sample,library", None, Some("lane4")), "S2;*");
    }

    #[test]
    fn two_reads_share_a_number_exactly_when_they_share_all_values() {
        let header = header();
        let reads: Vec<Record> = [None, Some(0), Some(1)]
            .into_iter()
            .flat_map(|reference| {
                [
                    None,
                    Some("lane1"),
                    Some("lane2"),
                    Some("lane3"),
                    Some("lane4"),
                    Some("lane5"),
                    Some("lane9"),
                ]
                .into_iter()
                .map(move |group| record(reference, group))
            })
            .collect();
        for keys in [
            "reference",
            "library",
            "sample,library",
            "read-group,reference",
            "reference,sample,library,read-group",
        ] {
            let stratifier = Stratifier::new(&header, &by(keys));
            for one in &reads {
                for other in &reads {
                    let (a, b) = (stratifier.stratum(one), stratifier.stratum(other));
                    assert_eq!(
                        a == b,
                        stratifier.values(a) == stratifier.values(b),
                        "{keys}: {one:?} and {other:?}"
                    );
                    assert_eq!(a == b, stratifier.name(a) == stratifier.name(b));
                }
            }
        }
    }

    #[test]
    fn strata_are_ranked_in_the_order_of_the_header() {
        let header = header();
        let ranked = |keys: &str| -> Vec<String> {
            let stratifier = Stratifier::new(&header, &by(keys));
            let mut strata: Vec<u64> = [
                (None, Some("lane3")),
                (Some(1), Some("lane3")),
                (Some(1), None),
                (Some(0), Some("lane3")),
                (Some(1), Some("lane1")),
                (Some(0), Some("lane2")),
            ]
            .into_iter()
            .map(|(reference, group)| stratifier.stratum(&record(reference, group)))
            .collect();
            strata.sort_by_key(|&stratum| stratifier.rank(stratum));
            strata.dedup();
            strata
                .into_iter()
                .map(|stratum| stratifier.name(stratum))
                .collect()
        };
        assert_eq!(ranked("reference"), ["chr1", "chr2", "*"]);
        assert_eq!(ranked("library"), ["LibA", "LibB", "*"]);
        assert_eq!(
            ranked("reference,library"),
            [
                "chr1;LibA",
                "chr1;LibB",
                "chr2;LibA",
                "chr2;LibB",
                "chr2;*",
                "*;LibB"
            ]
        );
        assert_eq!(
            ranked("library,reference"),
            [
                "LibA;chr1",
                "LibA;chr2",
                "LibB;chr1",
                "LibB;chr2",
                "LibB;*",
                "*;chr2"
            ]
        );
    }

    #[test]
    fn values_are_written_so_that_names_cannot_collide() {
        let text = |value: &str| written(Some(value.as_bytes()));
        assert_eq!(written(None), "*");
        assert_eq!(text("*"), "%2A");
        assert_eq!(text("a*"), "a*");
        assert_eq!(text("chr1"), "chr1");
        assert_eq!(text("gi|9|ref|NC_1.1|"), "gi|9|ref|NC_1.1|");
        assert_eq!(text("Lib A, 2nd"), "Lib A, 2nd");
        assert_eq!(text("a;b"), "a%3Bb");
        assert_eq!(text("50%"), "50%25");
        assert_eq!(text("a\tb\nc\u{7f}"), "a%09b%0Ac%7F");
        assert_eq!(text("Mücke"), "Mücke");
        assert_eq!(text("\u{85}"), "%C2%85");
        assert_eq!(written(Some(b"a\xffb")), "a%FFb");
        assert_eq!(text(""), "");

        let name =
            |values: &[&str]| name_of(&values.iter().map(|value| text(value)).collect::<Vec<_>>());
        assert_eq!(name(&["all"]), "%61ll");
        assert_eq!(name(&["all", "x"]), "all;x");
        assert_eq!(name(&["allele"]), "allele");
        // What would be one name without the escapes.
        assert_ne!(name(&["a;b", "c"]), name(&["a", "b;c"]));
        assert_ne!(name(&["a%3Bb"]), name(&["a;b"]));
        assert_ne!(name(&["*"]), name_of(&[written(None)]));
        assert_ne!(name(&["%61ll"]), name(&["all"]));
    }
}
