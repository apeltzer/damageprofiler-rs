//! Counting engine behind `damageprofiler-rs`.
//!
//! It is made for that program: a release may change the interface without notice
//! other than the version number. A pass takes these steps:
//!
//! 1. [`source`] reads SAM, BAM and CRAM into the format-independent [`record`]
//!    model.
//! 2. [`resolve`] finds the reference bases under each record, from its `MD` tag
//!    ([`md`]) or from a FASTA file ([`mod@reference`]).
//! 3. [`view`] turns record and reference into per-position events in molecule
//!    orientation.
//! 4. [`tally`] counts the events: the tensor of [`counts`] and the
//!    [`histogram`]s, all integers, which merge by addition.
//! 5. [`statistics`] summarises the histograms.
//!
//! 6. [`profile`] is the `profile` command's own counting and its files;
//!    [`library`] says which of its counts show the damage of a kind of
//!    library.
//! 7. [`pool`] runs the pass on one thread or on many, with the same result.
//! 8. [`sampling`] says which reads are counted when not all of them are.
//! 9. [`briggs`] gives the likelihood of a model of the damage, as mapDamage
//!    has it.
//! 10. [`pmd`] gives each read a score for its damage, and [`score`] writes
//!     the reads with it through [`sink`].
//! 11. [`rescale`] lowers the qualities of bases that may be damaged,
//!     and [`trim`] masks or clips the ends of reads.
//!
//! For the legacy output, [`java_format`] writes numbers as the Java runtime of
//! DamageProfiler 1.1 writes them, [`java_hash`] gives the order in which a
//! Java hash map hands out its keys, and [`legacy`] writes the files of the
//! Java tool.

pub mod briggs;
pub mod counts;
pub mod decay;
pub mod filter;
pub mod grouping;
pub mod histogram;
pub mod java_format;
pub mod java_hash;
mod json_layout;
pub mod legacy;
pub mod library;
pub mod mapdamage;
pub mod mask;
pub mod md;
pub mod pairs;
pub mod pass;
pub mod pattern;
pub mod plot;
pub mod pmd;
pub mod pmdtools;
pub mod pool;
pub mod profile;
pub mod program;
pub mod python_format;
pub mod r_format;
pub mod record;
pub mod reference;
pub mod rescale;
pub mod resolve;
pub mod sampling;
pub mod score;
pub mod selection;
pub mod sink;
pub mod source;
pub mod statistics;
pub mod strata;
pub mod tags;
pub mod tally;
pub mod trim;
pub mod view;

/// Version of the crate, as recorded in `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::VERSION;

    #[test]
    fn version_is_set() {
        assert!(!VERSION.is_empty());
    }
}
