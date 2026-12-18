//! Counting engine behind `damageprofiler-rs`.
//!
//! The engine is built up through milestone M1 of `PLAN.md`. So far it can take
//! a record from a file to alignment columns:
//!
//! 1. [`source`] reads SAM and BAM into the format-independent [`record`] model.
//! 2. [`resolve`] finds the reference bases under each record, from its `MD` tag
//!    ([`md`]) or from a FASTA file ([`mod@reference`]).
//! 3. [`view`] turns record and reference into per-position events in molecule
//!    orientation.
//! 4. [`tally`] counts the events: the tensor of [`counts`] and the
//!    [`histogram`]s, all integers, which merge by addition.

pub mod counts;
pub mod histogram;
pub mod java_format;
pub mod md;
pub mod record;
pub mod reference;
pub mod resolve;
pub mod source;
pub mod tally;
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
