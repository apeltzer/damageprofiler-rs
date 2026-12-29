# UDG and single-stranded libraries

How a library was made decides where damage shows. `--treatment` and `--library` tell the program, and it warns when the reads look like something else.

| Library | Where damage shows | Options |
| --- | --- | --- |
| Double-stranded, no UDG | `C>T` at the 5' end, `G>A` at the 3' end | none |
| Double-stranded, UDG-half | The first and last base, and `CpG` sites everywhere | `--treatment half` |
| Double-stranded, full UDG | `CpG` sites only | `--treatment full` |
| Single-stranded | `C>T` at both ends | `--library ss` |

UDG removes the uracils that damage leaves behind. A methylated `C` becomes a `T` directly, which UDG does not touch, and in mammals nearly all methylated `C`s are followed by a `G`: the `CpG` sites.

The options change neither what is counted nor `frequencies.tsv`. They say which of the counts are the damage, in the summary file and the report and for `fit`, `score` and `trim`.

## Get the data

The reads are simulated, 8,000 for each kind of library, since no small public file covers them all. They are test files of this project.

```sh
curl -L -o full.bam https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/tests/fixtures/kinds/ds_full.bam
curl -L -o half.bam https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/tests/fixtures/kinds/ds_half.bam
curl -L -o single.bam https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/tests/fixtures/kinds/ss_none.bam
```

## If you do not say it

```sh
damageprofiler-rs profile -i full.bam -o full-unknown
damageprofiler-rs profile -i half.bam -o half-unknown
damageprofiler-rs profile -i single.bam -o single-unknown
```

```text
8000 of 8000 records counted; 13 files written to full-unknown
  note: at the first 5′ base the reads show C>T at 30.6 % of Cs in CpG context but at 0.1 % of the others, as after full UDG treatment; they were counted as --treatment none
8000 of 8000 records counted; 13 files written to half-unknown
  note: outside CpG context the reads show C>T at 27.4 % of the first 5′ bases but at 0.4 % of the second, as after UDG-half treatment; they were counted as --treatment none
8000 of 8000 records counted; 13 files written to single-unknown
  note: at the 3′ end the reads show C>T (31.1 %) more often than G>A (0.0 %), as single-stranded libraries do; they were counted as --library ds
```

The notes compare the damage with the options. They are hints, not a verdict: with few reads there is none, and the laboratory's records count for more.

## Full UDG

```sh
damageprofiler-rs profile -i full.bam -o full --treatment full
```

```text
8000 of 8000 records counted; 13 files written to full
```

The note is gone. `counts.tsv` has the contexts apart. At the first base, `C`s in `CpG` context are damaged and the others are not:

```sh
awk -F '\t' '$2 == "5p" && $4 == 1 && $5 == "C" && $6 ~ /[CT]/' full/counts.tsv | cut -f 3-8
```

```text
+	1	C	C	CpG	399
+	1	C	C	nonCpG	412
+	1	C	T	CpG	164
-	1	C	C	CpG	354
-	1	C	C	nonCpG	750
-	1	C	T	CpG	168
-	1	C	T	nonCpG	1
```

The columns are strand, position, reference base, read base, context and count. Damage of all `C`s together would look half as strong as it is, so for such a library look at the `CpG` sites.

## Single-stranded

```sh
damageprofiler-rs profile -i single.bam -o single --library ss
awk -F '\t' '$3 <= 3 || $3 == "position"' single/frequencies.tsv | cut -f 2,3,13,14
```

```text
8000 of 8000 records counted; 13 files written to single
end	position	C>T	G>A
5p	1	0.30144404332129965	0.0013617793917385383
5p	2	0.2027815163750561	0.0046641791044776115
5p	3	0.13041495668034656	0.002229157378510923
3p	1	0.31087847064178425	0
3p	2	0.201301720130172	0.001756697408871322
3p	3	0.13594890510948904	0.0009066183136899365
```

`C>T` (third column) is high at both ends, and there is no `G>A` (fourth). With `--library ds`, the damage at the 3' end would have been missed in the report.

## The other commands

`fit` takes the kind of library from the summary file. `score` needs the options again:

```sh
damageprofiler-rs fit -i single/damageprofiler-rs.json -o single
damageprofiler-rs score -i single.bam --library ss --table single/scores.tsv
```

```text
note: the run had no reference file, so the composition of the genome is taken from the reference bases under the reads
3 files written to single
8000 of 8000 records scored
```

`trim` can take how far to mask from the treatment. After UDG-half, two bases at each end:

```sh
damageprofiler-rs trim -i half.bam -o half-masked.bam --treatment half
```

```text
8000 of 8000 records trimmed, 32000 bases masked; written to half-masked.bam
  2 bases at the 5' end and 2 at the 3' end
```

## Next

- [The kind of library](../profile-output.md#the-kind-of-library), with the rules behind the notes
- [Output of trim](../trim-output.md), with other ways to say how far
