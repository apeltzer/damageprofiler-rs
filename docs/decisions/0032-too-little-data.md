# 0032: Too little data for a fit

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M5-07 |
| Question | [PLAN.md](../../PLAN.md), milestone M5: "Defined behaviour and output when data are insufficient" |
| Code | `Parameter::range`, `Estimate::unknown` in [`briggs/fit.rs`](../../crates/damageprofiler-core/src/briggs/fit.rs), `Interval::known` in [`decay.rs`](../../crates/damageprofiler-core/src/decay.rs), [`fit.rs`](../../crates/damageprofiler-rs/src/fit.rs) of the command |
| For users | [Too little data](../fit-output.md#too-little-data) |

## What was wrong

- 100,000 simulated reads without damage gave `delta_s` 1 and `lambda` 0.999, beside intervals from 0 to 1. Who reads only the estimates sees heavy damage.
- Without a transition or without any difference, `theta` was 0.00000008 with a lower end above 0, and `rho` 424,664. The likelihood rises towards 0 and infinity without reaching them, and these were the places where the search stopped.
- A file without reads gave tables with a header only, so a workflow that joins samples lost the sample.
- A few reads that happened to cover no `G`, without a reference file, were an error with exit code 2.

## What the other tools do

mapDamage 2.2.3 was run on none and on the first 1, 5, 20 and 100 reads of `simulated.sam`, with 2,000 iterations. All five runs ended with exit code 0 and files of the damage model. Means of the posterior distributions, beside the 95% intervals of `fit`:

| Reads | `DeltaS` of mapDamage | `delta_s` of `fit` | `Lambda` of mapDamage | `lambda` of `fit` |
| --- | --- | --- | --- | --- |
| 0 | 0.45 | `NA` (0 to 1) | 0.46 | `NA` (0 to 1) |
| 1 | 0.51 | `NA` (0 to 1) | 0.63 | `NA` (0 to 1) |
| 5 | 0.60 | `NA` (0 to 1) | 0.58 | `NA` (0 to 1) |
| 20 | 0.87 | 1 (0.69 to 1) | 0.35 | 0.31 (0.21 to 0.46) |
| 100 | 0.93 | 1 (0.83 to 1) | 0.30 | 0.28 (0.23 to 0.37) |

The first three rows are mostly the priors. mapDamage prints a warning if `C>T` and `G>A` at the ends are below 0.01 together, and goes on. It did so for 0 reads and for 1, but not for 5, where a single change is a high frequency. So that threshold is about the damage and not about the number of reads.

## Decided

- **`NA` if the interval is all that is possible.** Then the data exclude no value at 95%, and the most likely one is an accident. The rule needs no threshold of its own, and works for few reads and for many without damage. The interval is written as before.
  *Alternative:* keep the estimate and add a column that marks it. That loses nothing, but the misleading number stays in the column that is read first.
- **No least number of reads.** What a number of reads is worth depends on the damage: above, 20 reads with much damage limit `lambda`, and 100,000 without any do not. `--min-reads-per-stratum` of `profile` leaves out small groups if that is wanted.
- **Every set of reads has all its lines**, with `NA` if there was nothing to count.
- **Only the priors: no output.** Without a single count there are no draws, and `posterior.tsv` has no lines for the set. With few counts the posterior distribution is written, since it was asked for and is right, and a message says that it is mostly the prior.
- **Values next to an end of the range are the end**: within 0.000001 of it, or for `rho`, which is a ratio, beyond 0.00001 and 100,000. A real rate of one in a million would need far more bases than are counted at the ends to be seen.
- **Too few reads are no error, a wrong reference is.** Reads that do not cover all four bases get `NA` and a message that names the two ways out, exit code 0.
- **No verdict** such as "damaged" or "not damaged". `decay.tsv` has the p-value, and the upper end of the amplitude says what damage the data allow.

## Checked

- The test for decay is on the safe side for few reads too. Without decay, in 2,000 simulations each of both ends of 12 positions:

  | Reads per position | Frequency | p < 0.05 | p < 0.01 |
  | --- | --- | --- | --- |
  | 1 | 0.1 | 1.0% | 0.2% |
  | 2 | 0.3 | 2.1% | 0.7% |
  | 3 | 0.02 | 0.6% | 0.0% |
  | 5 | 0.1 | 1.5% | 0.1% |
  | 20 | 0.02 | 1.7% | 0.6% |
  | 100 | 0.02 | 1.2% | 0.2% |
  | 400 | 0.3 | 1.6% | 0.4% |

- An estimate is `NA` exactly if the interval is all that is possible, for 1 to 300 drawn counts of each base per position.
- `fit` on one read and on none is among the runs whose output has to be the same on every platform.
