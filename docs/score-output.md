# Output of `damageprofiler-rs score`

```sh
damageprofiler-rs score -i sample.bam -o scored.bam [--table scores.tsv] [-r reference.fa] \
    [--threshold 3] [--upper-threshold SCORE] [--no-tag] [--output-format sam] \
    [--library ds] [--treatment none] [--min-baseq 0] [--compat pmdtools-0.60] [--threads 1]
```

gives each read its PMD score: the logarithm of how much more likely its bases are if the molecule is ancient than if it is modern. A score above 3 is commonly taken as a sign of an ancient molecule, and a read with a low score need not be modern: most ancient reads show no damage.

`-o`, `--table` or both are needed. `-` is standard output, for one of them.

[`profile`](profile-output.md#scores-in-the-same-pass) can write both files in the pass in which it counts, with `--score-output` and `--score-table`.

## The reads

`-o` writes SAM, BAM or CRAM by the end of the name, or as `--output-format` says; BAM on standard output. CRAM needs `-r`. Every read is written as it was, in the same order, with the score in the tag `DS:Z:`, rounded to three decimals. A tag `DS` that was there is replaced. The header gets a `@PG` line.

- `--threshold` writes only reads with this score or a higher one, `--upper-threshold` only those with a lower one. Scores are compared before they are rounded. A read without a score is not written with either.
- `--no-tag` writes the reads without the tag.

## The table

| Column | |
| --- | --- |
| `read`, `flag` | Name and flags |
| `reference`, `position` | Where it is aligned, from 1; `*` and 0 if it is not |
| `score` | The score, `NA` if it has none |
| `sites` | The number of bases that the score comes from. With 0 the score is `0.0` and says nothing |

There is a line for every read of the input, whatever the thresholds.

## Which bases count

| `--library` | Bases |
| --- | --- |
| `ds` | Reference `C` read as `C` or `T`, by the distance from the 5' end, and reference `G` read as `G` or `A`, by the distance from the 3' end |
| `ss` | Reference `C` read as `C` or `T`, by the distances from both ends |

After UDG (`--treatment full`) only those in CpG context count, and with `half` also those at the ends of the read where damage shows. The context at the edge of a read is known with `-r` only. Bases below `--min-baseq` do not count.

The reference bases come from the FASTA with `-r`, else from the `MD` tags. Not scored are reads that are not mapped, have no bases or qualities, run past the end of their reference sequence, or have an `MD` tag that does not fit when there is no `-r`. Standard error says how many. A mapped read without an `MD` tag ends the run if `-r` is not given. Secondary, supplementary and duplicate reads are scored like others.

Each read of a pair is scored by itself.

## Compared with PMDtools

For double-stranded libraries without treatment the scores are those of PMDtools 0.60, except for reads that it reads wrongly. After UDG small differences come from the bases at the edges of a read. **For single-stranded libraries they are not the same:** PMDtools counts each base twice, so its thresholds do not carry over. `--compat pmdtools-0.60` gives PMDtools' scores in every case. All differences are listed in [deviations.md](deviations.md#the-pmd-score).

| PMDtools | `score` |
| --- | --- |
| `--threshold`, `--upperthreshold` | `--threshold`, `--upper-threshold` |
| `--writesamfield` | always, unless `--no-tag` |
| `--header` | always |
| `--ss` | `--library ss` |
| `--UDGhalf`, `--CpG` or `--UDGplus` | `--treatment half`, `--treatment full` |
| `--requirebaseq` | `--min-baseq` |
| `--printDS` | `--table` |
