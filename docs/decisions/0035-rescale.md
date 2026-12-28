# 0035: Rescaling base qualities

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M6-03 |
| Question | How `rescale` lowers base qualities, which place in the molecule a base has, and what `--compat mapdamage-2.2.3` reproduces |
| Code | [`rescale.rs`](../../crates/damageprofiler-core/src/rescale.rs) computes, [`pass.rs`](../../crates/damageprofiler-core/src/pass.rs) is what it shares with `score`, [`rescale.rs`](../../crates/damageprofiler-rs/src/rescale.rs) and [`output.rs`](../../crates/damageprofiler-rs/src/output.rs) are the command |

## Decided

- **The formula and the tag are mapDamage's**, down to the order of the operations: `MR:f:` with five decimals.
- **The place of a base is that of `profile`.** The table is made from the counts of `profile`, so a base has to be looked up where it was counted. With mapDamage's rule, the first aligned base after a clip of five would get the probability of the first base of the molecule.
- **Both reads of a pair are rescaled, each for its own end of the fragment** ([decision 0022](0022-pairs.md)). mapDamage takes the 5' end for both, which is the same for a double-stranded library whose ends are alike. In a single-stranded one the last read shows the damage of the 3' end as `G>A`, which the table of the 5' end does not have.
- **`--compat mapdamage-2.2.3`** has mapDamage's places and its rule for pairs.
- **The table is a file of its own**, from `fit --mcmc` or from mapDamage. The command does not fit: the Markov chain should be looked at before its result goes into the data.
- **A read that has the tag `MR` ends the run**, as in mapDamage.
- **`MD` tags will do** where no reference is given. mapDamage needs the FASTA file.

## Not here

- A table for each library or read group in one run. `correction.tsv` has them with `profile --by`; so far the lines for all reads are used.
- Probabilities from the maximum of the likelihood, without the chain.
- The table of substitutions before and after that mapDamage prints.

## Checked

- **mapDamage's own test** of rescaling, nine reads: the same.
- **Recorded from the container:** 154 reads of every shape, on both strands and in pairs, once with other lengths, 2,000 simulated ones, and reads with skipped regions, with a table in which no two numbers are alike. With `--compat` every line is the same but for the skipped regions (D-23).
- **mapDamage on real data:** the first 60,000 reads of `HG00096.chrom20`, in pairs, both mammoth mitochondria, modern reads from bwa mem and RNA from STAR, and the older fixtures, 99,714 reads together: the same but for reads with skipped regions.
- **Speed:** 2.9 million reads of 100 bases (`HG00096.chrom20`, 318 MB), BAM to BAM, on an Apple M3 Max: 9.3 s on one thread and 1.6 s with eight, half of which pack BAM.
- **Planted mistakes:** 30 of 32 are caught by the tests. The other two change nothing that can be seen: how a tie is rounded, which the logarithm never gives exactly, and the order in which probabilities are added up.
- **Platforms:** `cargo xtask determinism` gives the same on arm64 and x86-64 (6,106 runs).
