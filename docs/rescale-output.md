# Output of `damageprofiler-rs rescale`

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results/
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results/ --mcmc
damageprofiler-rs rescale -i sample.bam -r reference.fa -o rescaled.bam --correction results/correction.tsv
```

lowers the base quality of every `T` where the reference has a `C`, and of every `A` where it has a `G`, by how likely it is damage at its place in the molecule. A variant caller then gives such bases less weight. It is what mapDamage does with `--rescale`.

## The reads

`-o` writes SAM, BAM or CRAM by the end of the name, or as `--output-format` says; BAM on standard output. CRAM needs `-r`. Every read of the input is written, in the same order, with nothing changed but:

- the base qualities. With `e` the error probability that a quality stands for and `p` the probability of damage, the new one is `1 - (1 - e) * (1 - p)`, rounded to a whole quality;
- the tag `MR:f:`, the sum of `p` over the bases concerned: how many damaged bases to expect in the read. A read with none has 0.

The header gets a `@PG` line.

Written as they were, without the tag, are reads that are not mapped, have no bases or qualities, run past the end of their reference sequence, or have an `MD` tag that does not fit when there is no `-r`. Standard error says how many. A mapped read without an `MD` tag ends the run if `-r` is not given, and so does a read that has the tag `MR` already, since its qualities would be lowered twice. Secondary, supplementary and duplicate reads are rescaled like others.

## The probabilities

`--correction` takes

- `correction.tsv` of [`fit --mcmc`](fit-output.md), of which the lines for all reads (`all`) are used, or
- `Stats_out_MCMC_correct_prob.csv` of mapDamage, also as `fit --emit mapdamage-2.2.3` writes it.

Bases further from the ends than the table goes are not changed. `--length-5p` and `--length-3p` make the stretch shorter.

A file with several libraries that differ in their damage should be split by library before: one table is used for all reads.

## Which place a base has

As in `profile`, from whose counts the table comes: a base has a distance from both ends of the molecule, clipped bases included, and the nearer end decides, in the middle the 3' end. A read of a pair that was not merged shows one end of its fragment only: the first read the 5' end, and the last one the 3' end, seen from the other strand.

## Compared with mapDamage

For single and merged reads without clipping the result is that of mapDamage 2.2.3 with the same table. `--compat mapdamage-2.2.3` gives mapDamage's result for all others too: it counts from the ends of the alignment instead of the molecule, takes the 5' end for both reads of a pair, and leaves out pairs whose reads do not face each other. All differences are listed in [deviations.md](deviations.md#rescaling).

| mapDamage | `rescale` |
| --- | --- |
| `--rescale`, `--rescale-only` | the command, after `fit --mcmc` |
| `-d FOLDER` | `--correction FILE` |
| `--rescale-out` | `-o` |
| `--rescale-length-5p`, `--rescale-length-3p` | `--length-5p`, `--length-3p` |
| a FASTA file | `-r`, or the `MD` tags |

The table of substitution frequencies before and after that mapDamage prints is not written.
