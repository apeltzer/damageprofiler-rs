# Spike: three ways to run the worker pool

The record of the measurement behind [docs/decisions/0002-threads.md](../../docs/decisions/0002-threads.md), which chose `crossbeam-channel` for the pool of [`damageprofiler_core::pool`](../../crates/damageprofiler-core/src/pool.rs).

[other-pools.patch](other-pools.patch) adds the two alternatives to the library: the channels of the standard library and rayon. With the patch applied, the environment variable `DPRS_POOL` chooses between `crossbeam` (the default), `std` and `rayon` for a run with more than one thread. The decision record has the commands and the results.

The patch applies to the commit that added it and is not kept up to date. The alternatives have no tests and do not pass on a panic of a worker as the real pool does; they exist to be timed.
