//! Counting engine behind `damageprofiler-rs`.
//!
//! The engine is built up through milestone M1 of `PLAN.md`. So far it has the
//! record model ([`record`]) and the alignment views ([`view`]) that turn a
//! record into per-position events in molecule orientation.

pub mod record;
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
