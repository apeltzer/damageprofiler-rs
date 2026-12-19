# Spike: every division of threads between unpacking and counting

The record of the measurement behind the division of threads in [docs/decisions/0007-speed.md](../../docs/decisions/0007-speed.md), which [`Threads::unpacking`](../../crates/damageprofiler-core/src/pool.rs) and `RecordSizes` in [`source.rs`](../../crates/damageprofiler-core/src/source.rs) implement.

[unpackers-from-the-environment.patch](unpackers-from-the-environment.patch) makes the number of threads that unpack a BAM file a setting: with the patch applied, the environment variable `DPRS_UNPACKERS` gives it for a run with more than one thread, between one and one less than all of them. The decision record has the commands and the results.

The patch applies to the commit that added it and is not kept up to date. It exists to be timed.
