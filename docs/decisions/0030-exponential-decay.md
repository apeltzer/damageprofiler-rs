# 0030: An exponential decay for every group, and its test

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M5-05 |
| Question | [PLAN.md](../../PLAN.md), milestone M5: "Exponential-decay fit per stratum, likelihood-ratio test, q-values across strata", after PyDamage and metaDMG |
| Code | [`decay.rs`](../../crates/damageprofiler-core/src/decay.rs), and `fit` in [`fit.rs`](../../crates/damageprofiler-rs/src/fit.rs) |
| Evidence | The unit tests of `decay.rs`; [`tests/fit.rs`](../../crates/damageprofiler-rs/tests/fit.rs) against PyDamage 1.0, recorded in `tests/golden/pydamage`, and against the numbers a simulation was drawn with |

## What PyDamage does

From the source of version 1.0. For each reference it counts `C>T` from the 5' end of the molecules, on reverse reads as `G>A` at the right end of the alignment. It fits a geometric curve between a lowest and a highest frequency, and a constant, to the frequencies, by least squares with a Huber loss, every position weighing the same. Then it takes the binomial likelihoods of the counts under both and compares twice their difference with chi-squared of two degrees of freedom. The p-values of all references are adjusted after Benjamini and Hochberg. A logistic regression predicts how accurate the call is.

metaDMG fits a curve of the same shape with a beta-binomial likelihood. Its C++ code states no licence, so it was not read; this follows from its paper and its documentation alone.

## Decision

- **The curve** is `background + amplitude * (1 - decay)^(position - 1)`, so `amplitude` is how much more frequent damage is at the first base than far from the end.
- **Maximum likelihood** with binomial counts, not least squares: a position with 5 bases does not weigh as much as one with 500, and the test compares the maxima that its theory is about. For a given decay the log-likelihood is concave and has one maximum; the decay is searched for over its whole range. Nothing is random.
- **95% intervals** from the likelihood, as for the damage model ([decision 0027](0027-maximum-likelihood.md)).
- **The test is that of PyDamage:** chi-squared with two degrees of freedom. The theory behind it does not quite hold, as the decay means nothing without an amplitude and the amplitude cannot be negative. Measured, it is on the safe side (below). *Alternative:* p-values from simulated reads, which are exact but need random numbers and thousands of fits for a small p-value.
- **q-values after Benjamini and Hochberg over the groups.** All reads together have a p-value and no q-value, since they are the sum of the groups and not one more finding. Groups without a base that can show damage do not count.
- **Both ends together**, with the same three numbers, unless `--ends` says otherwise. PyDamage uses the 5' end alone; the other end doubles the data, which helps small groups most.
- **The damage is that of the kind of library** ([decision 0019](0019-library-and-treatment.md)): `C>T` at both ends of a single-stranded one, and only CpG context after UDG.
- **12 positions unless given**, by `--positions` as for the damage model. PyDamage takes 13. Where damage falls off slowly, more positions show more.
- **Always written,** as `decay.tsv` with a line for each group, and in `fit.json`. It takes about a millisecond for a group. *Alternative:* an option or a command of its own.
- **No verdict.** The table does not say "ancient". PyDamage's predicted accuracy stays out, by OP-10.

## Evidence

- **No better curve exists.** For eight small tables of counts, none of the half million points of a fine grid has a higher likelihood, and the intervals end where the grid says.
- **PyDamage 1.0** from its pinned container, on 13 contigs of 10 to 400 reads (`tests/fixtures/make_decay.py`), with 12 and with 30 positions, against `--ends 5p`: the same contigs have a q-value below 0.05, the p-values differ by at most 0.02, and ours are the lower ones, as they should be at the maximum. The curves agree within the errors of both. Over 30 positions PyDamage puts the decay of `strong_400` at 0.39 and this tool at 0.32; it was drawn with 0.3.
- **The simulation.** With both ends, the intervals of all six contigs with 40 reads or more and damage hold the numbers they were drawn with, with q-values below 0.001. None of the six without has a p-value below 0.05.
- **False alarms.** Of 10,000 simulated tables without decay, for each of 14 combinations of 5 to 400 bases at a position, 12 or 30 positions, and one or both ends, 0.8 to 2.3% had a p-value below 0.05 and 0.2 to 0.4% one below 0.01.
- **Real data.** Of the ancient samples, `jk2067`, `jk2134-ena`, `jk2782-mammoth-mt` and `jk2802-mammoth-mt` have p-values below 1e-15; `jk2067-downsampled`, with a tenth of the reads and an amplitude of 0.7%, has 0.14. Four modern ones with 197 to 7,042 reads have 0.15 to 1. **The fifth, `hg00096-chr20`, has p = 0 with an amplitude of 4.2%, and no damage:** in its 2.9 million reads the first base is a `T` too often, over a `C` (4.7%) as over an `A` (4.7%). The curve then has a `decay` of 1.

## Limits

- **Many reads make anything significant.** The counts are taken as independent. With millions of reads a small bias in the first bases gives a tiny p-value. Look at `amplitude` and its interval first. metaDMG's beta-binomial allows for such scatter; this does not.
- The interval of the amplitude has one degree of freedom and the test two, so an interval can begin just above 0 where the p-value is 0.1.
- **Only the substitution of damage is looked at.** A bias of the first base towards `T` passes for damage, as in `hg00096-chr20` above. The sign of it is a `decay` near 1 with other substitutions as frequent at that base, in `frequencies.tsv` or the plot. After UDG-half a `decay` near 1 is as it should be.
- Decay is not age: the test asks whether damage falls off from the ends, and no more.
- After UDG-half the first base counts every context and the others CpG alone, so the curve is a mixture there.
