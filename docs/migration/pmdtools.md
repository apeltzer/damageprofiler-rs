# From PMDtools

PMDtools is one program for several tasks. Here they are commands of their own:

| Task | PMDtools 0.60 | Here |
| --- | --- | --- |
| Keep reads that are likely ancient | `--threshold` | `score` |
| Damage at the ends | `--deamination`, `--platypus`, `--first` | `profile` |
| Lower the qualities of damaged bases | `--adjustbaseq` | `rescale`, by another method |
| Mask the ends of reads | `--maskterminaldeaminations` | `trim` |

## Common calls

**Keep reads with a score of 3 or more**, `samtools calmd -u sample.bam reference.fa | samtools view -h - | pmdtools --threshold 3 --header | samtools view -b - > ancient.bam`:

```sh
damageprofiler-rs score -i sample.bam -r reference.fa -o ancient.bam --threshold 3
```

BAM files are read and written directly, and with `-r` the reads need no `MD` tags, so `samtools` is not needed. The header is always written.

**A table of the damage**, `samtools view sample.bam | pmdtools --deamination --UDGhalf`:

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results --treatment half --emit pmdtools-0.60
```

The table is `results/compat/pmdtools/deamination.txt`.

**Both in one pass:**

```sh
damageprofiler-rs profile -i sample.bam -r reference.fa -o results --score-output ancient.bam --score-threshold 3
```

## What changes

- **Thresholds for `--ss` do not carry over.** With `--ss`, PMDtools counts each base twice. `score --library ss` does not, and its scores are nearer to 0. `--compat pmdtools-0.60` gives the scores of PMDtools.
- **For double-stranded libraries the scores are the same**, but for reads that PMDtools reads wrongly and, after UDG, small differences from the bases at the edges of a read.
- **`score` adds the tag `DS`** unless `--no-tag` is given. In PMDtools `--writesamfield` asks for it.
- **A tag `DS` that a read already has is not trusted.** PMDtools takes the score from there without `--writesamfield`.
- **`profile` leaves out duplicates and secondary, supplementary and QC-fail reads.** PMDtools counts them. `--exclude-flags unmapped` does too.

[Deviations](../deviations.md#pmdtools-060) has every difference.

## Which reads

`score` scores every read and leaves out only by score. To choose reads by anything else, let `samtools` do it first:

```sh
samtools view -u -q 30 sample.bam | damageprofiler-rs score -i - -r reference.fa -o ancient.bam --threshold 3
```

`profile` has filters of its own:

| PMDtools 0.60 | Here | |
| --- | --- | --- |
| `-n`, `--number` | `profile --max-reads` | |
| `-c`, `--chromosome` | `profile --references` | Also several |
| `-m`, `--requiremapq` | `profile --min-mapq` | |
| `--readlength` | `profile --min-length --max-length` | The same number for both. The length of a pair is that of its fragment, unless `--pairs reads` is given |
| `--minlength` | `profile --min-length` | |
| `--maxlength` | `profile --max-length` | |
| `-q`, `--requirebaseq` | `profile --min-baseq`, `score --min-baseq` | |
| `--notreverse` | `profile --exclude-flags 0xf14` | The flags left out by default, and reads on the reverse strand |
| `--minGC`, `--maxGC` | none | |
| `--perc_identity` | none | `identity.tsv` has the identities. PMDtools does not count `C>T` and `G>A` as differences here |
| `--noclips`, `--onlyclips`, `--noindels`, `--nodeletions`, `--noinsertions`, `--onlydeletions`, `--onlyinsertions` | none | |
| `-b`, `--basic`, `--terminal`, `--customterminus` | none | |

## Library and treatment

| PMDtools 0.60 | Here | |
| --- | --- | --- |
| `--ss` | `score --library ss`, `profile --library ss` | The files of `--emit` do not change with it |
| `--UDGhalf` | `score --treatment half`, `profile --treatment half` | |
| `--CpG`, `--UDGplus` | `score --treatment full`, `profile --treatment full` | |
| `--UDGminus` | `score --treatment none`, `profile --treatment none` | The default. In PMDtools it does nothing |
| `--noCpG` | none | `counts.tsv` has the counts outside CpG context |
| `--Ecoli`, `--EcoliCpG` | none | |

PMDtools treats a read as UDG-treated if the text `UDG` is anywhere in its line, such as in the read group. Here only `--treatment` decides.

## Scores

| PMDtools 0.60 | Here | |
| --- | --- | --- |
| `-t`, `--threshold` | `score --threshold` | This score or a higher one, as in PMDtools |
| `--upperthreshold` | `score --upper-threshold` | |
| `--writesamfield` | none | Always, unless `--no-tag` is given |
| `--header` | none | Always |
| `-p`, `--printDS` | `score --table` | With read names and positions |
| `--stats` | none | The numbers of reads go to standard error |
| `--polymorphism_ancient`, `--polymorphism_contamination`, `--PMDpparam`, `--PMDconstant` | none | Fixed at the defaults of PMDtools: 0.001, 0.001, 0.3 and 0.01 |
| `--PMDSprim`, `--PMDSprimthreshold` | none | |

## Damage tables

| PMDtools 0.60 | Here | |
| --- | --- | --- |
| `-d`, `--deamination` | `profile --emit pmdtools-0.60` | `deamination.txt`, and `frequencies.tsv` with this tool's own rules |
| `--platypus` | `profile --emit pmdtools-0.60` | `platypus.txt` |
| `--first` | `profile --emit pmdtools-0.60` | `first.txt`. In PMDtools 0.60 the option ends with an error |
| `--range` | `profile --window` | The files of `--emit` always have 30 positions |
| `--basecomposition`, `-r`, `--refseq` | `profile -r --around` | `composition.tsv` |
| `--samtoolspath` | none | Not needed |
| `--estimate`, `--estimatebase` | none | There is no estimate of contamination |

## Changing reads

| PMDtools 0.60 | Here | |
| --- | --- | --- |
| `-a`, `--adjustbaseq` | `rescale --correction` | Another method: the probabilities come from the damage of the sample, by `fit --mcmc`, and not from a fixed curve |
| `--adjustbaseq_all`, `--adjustss` | none | |
| `--maskterminaldeaminations` | `trim --length-5p --length-3p --only-damage` | Masks every base that damage can have changed, whatever it was read as. PMDtools 0.60 masks at most one base of a read. Its `N` stands for `N` + 1 positions |
| `--maskterminalbases` | `trim --length-5p --length-3p` | In PMDtools 0.60 the option changes nothing |
| `--maskss`, `--flagss`, `--Leipzigsimple` | none | |

## Other options

| PMDtools 0.60 | Here | |
| --- | --- | --- |
| `--dry` | none | |
| `--printalignments`, `--verbose` | none | |
| `--version` | `damageprofiler-rs --version` | |
| `-h`, `--help` | `damageprofiler-rs --help` | |
