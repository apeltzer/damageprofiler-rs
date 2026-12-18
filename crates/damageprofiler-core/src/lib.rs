//! Counting engine behind `damageprofiler-rs`.
//!
//! Nothing is implemented yet. The design is described in `PLAN.md`, section 8;
//! the engine arrives with milestone M1.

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
