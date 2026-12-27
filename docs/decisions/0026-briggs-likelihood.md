# 0026: The likelihood of the damage model

| | |
| --- | --- |
| Status | Accepted on 2026-12-27. The matrix of substitutions was put to the maintainer, who chose the correct one the same day |
| Issue | M5-01 |
| Question | [PLAN.md](../../PLAN.md), milestone M5: "Briggs-model likelihood in mapDamage's formulation, HKY85 and Jukes-Cantor" |
| Code | [`briggs.rs`](../../crates/damageprofiler-core/src/briggs.rs) and [`briggs/smoother.rs`](../../crates/damageprofiler-core/src/briggs/smoother.rs). `fit` uses them since M5-02 |
| Evidence | [`tests/briggs_against_mapdamage.rs`](../../crates/damageprofiler-core/tests/briggs_against_mapdamage.rs) against the golden cases `r/briggs-*`; the unit tests of both files; the measurements below |

## What mapDamage 2.2.3 does

From `Rscripts/stats/` (`main.R`, `function.R`, `data.R`), and confirmed by the recorded runs:

- It sums `misincorporation.txt` over sequences and strands, for the first 12 positions (`--seq-length`) of each end. A base read as it is includes the bases deleted from the read.
- The read bases under each reference base at each position are one multinomial draw. Their probabilities come from a matrix of substitutions (HKY85, or Jukes-Cantor with `--jukes-cantor`), then damage: with the overhang probability `la` and the nick frequency `nu` of the position, `C>T` has `nu * (la * DeltaS + (1 - la) * DeltaD)` and `G>A` the same with `1 - nu`.
- `la` is half the probability that a geometric length exceeds the position, or a negative binomial one with `--var-disp`.
- `nu` is not a parameter. By default it is the share of the `C>T` frequency in the sum of those of `C>T` and `G>A`, smoothed with `gam(y ~ s(x))` at each end and cut to 0 to 1. `--use-raw-nick-freq` leaves out the smoothing. `--fix-nicks` sets 1 at the 5' end and 0 at the 3' end, and so does the default if a position has no such substitution or lacks a reference base. `--single-stranded` sets 1.
- **Its HKY85 matrix is the transpose of the one the likelihood needs.** `getPmat` returns `solve(t(B), E %*% t(B))`, which for `Q = B L B^-1` is the transpose of `exp(Q)`. The likelihood takes the row of the reference base, so it uses the probability of `A` given `C` where that of `C` given `A` belongs. The rows then do not add up to 1: with the composition of the test (31 % `A`, 19 % `C`) and `Theta` 0.0053, that of `A` adds up to 1.00126. With equal shares, as with `--jukes-cantor`, the matrix is symmetric and nothing is wrong.
- `Rho` multiplies the transversions, so it is the rate of transversions relative to transitions.

## Decision

- **The same model, with the matrix the right way round** (D-38 in [docs/deviations.md](../deviations.md#the-damage-model)). This follows decision [0017](0017-mapdamage-tables.md): the function, not the defect. *Alternative, turned down by the maintainer on 2026-12-27:* mapDamage's transpose, for numbers closer to its estimates.
  - It holds for all that is built on this likelihood: the fit (M5-02), the MCMC (M5-03) and the correction probabilities (M5-04), also where they write files in mapDamage's layout. There is no option for the transpose.
  - Estimates with HKY85 can therefore differ from mapDamage's for a reason that is not an error of this tool. How far was measured with M5-02: decision [0027](0027-maximum-likelihood.md#the-effect-of-mapdamages-transposed-matrix). With `--jukes-cantor` both tools have the same matrix, so that is where their estimates can be compared directly.
  - The transpose stays in the tests alone. `Model::log_likelihood_with` takes any matrix, so they can compare every other part with mapDamage.
- **0 where nothing happened.** A count of 0 with probability 0 adds nothing. mapDamage has NaN there, and stops. `lambda` = 0 gives an overhang probability of 1/2 at every position, the limit, where R has NaN (D-39).
- **A closed form for HKY85**, written with `expm1`, so no eigenvectors and no linear-algebra crate. Jukes-Cantor is HKY85 with equal shares and `rho` = 1, not code of its own.
- **gam's smoother in own code**, for 5 to 49 positions. It is linear in the data, so it is a matrix that depends on the number of positions alone. gam's search for its smoothing parameter stops at a trace of 4.99974 where 5 is meant, and R's code integrates with 0.333 for a third; both are taken over, since a smoother with a trace of exactly 5 differs in the fifth decimal. Below 5 positions the trace cannot be 5, and from 50 on gam places fewer knots than positions; both are an error that names the range. *Alternative:* a trace of exactly 5, which is simpler and as good a smoother, but could not be tested against mapDamage closely.
- **`libm` 0.2.16 for logarithms, exponentials and the gamma function**, pinned exactly and without its feature `arch`. It is Rust code that runs the same operations on every platform, as decision [0008](0008-determinism.md) asks. A test compares two likelihoods to the last bit and runs in CI on the three platforms.
- **Not taken over:** `--nu-samples`, a simulation of nicks that is not seeded and that mapDamage's own posterior predictive step refuses.
- **What the counts of a deletion are is left to M5-02**, which connects the model to the counts of `profile`: mapDamage counts a deleted base as unchanged, `profile` leaves it out. Decided there: it is left out.

## Evidence

- **Recorded numbers.** `tests/fixtures/r/briggs.R` calls mapDamage's own functions in its container on four recorded `misincorporation.txt`, and writes each step with 17 digits. One of the four is new: `mapdamage/simulated`, 2,000 reads drawn after a simplified Briggs model by `make_simulated.py`, so that the nick frequencies change along the read at both ends.

  | Step | Compared | Largest difference allowed |
  | --- | --- | --- |
  | Counts, both ends and each alone | 4 × 48 rows | none |
  | Substitutions, transposed | 16 matrices | 1e-14 |
  | Overhangs | 18 vectors; 3 more, of `lambda` 0, are NaN in R | 1e-14 |
  | Smoother of 12 positions | 144 numbers | 1e-9 |
  | Nick frequencies, four kinds | 4 × 12 vectors | 1e-9 |
  | Log-likelihood with mapDamage's matrix | 192 | 1e-7 |

  The 96 with Jukes-Cantor are also compared without a matrix from outside.
- **Recorded on one processor, checked on another.** The cases were recorded under emulation on a Mac. On the x86_64 machines of CI, R's `eigen()` gives the HKY85 matrix with other last digits, about 1e-16 apart. So these four cases have a tolerance of 1e-11 in `cargo xtask golden --check`, relative for numbers above 1; every other case is still compared byte for byte.
- **The smoother at other lengths.** Compared once with gam 1.22-8 on R 4.6.2 for all 45 lengths from 5 to 49: the largest difference is 1.3e-9. For 12 positions that gam gives what the one in mapDamage's container gave. The ignored test `the_smoother_is_that_of_gam_at_other_lengths` repeats it.
- **Properties.** The rows of the matrix add up to 1 and keep the composition; two steps of time are one of their sum; the likelihoods of all outcomes of a small draw add up to 1.
- **Platforms.** The tests, with the comparison to the last bit, pass as an arm64 build and as an x86_64 build under Rosetta 2.
- **Planted mistakes.** 16, among them ends not mirrored, `C>T` and `G>A` swapped, the wrong end's `lambda`, a third for 0.333 and a different tolerance of the search: all were caught.
