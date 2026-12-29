# A single genome

This tutorial profiles one ancient sample against one reference and reads the result. The sample is a mammoth, captured for its mitochondrial genome and sequenced without UDG treatment. It has 1,197 mapped reads, so everything runs in an instant.

## Get the data

```sh
curl -L -o mammoth.bam https://raw.githubusercontent.com/nf-core/test-datasets/eager/testdata/Mammoth/bam/JK2782_TGGCCGATCAACGA_L008_R1_001.fastq.gz.tengrand.fq.combined.fq.mapped.bam
curl -L -o mammoth.fasta https://raw.githubusercontent.com/nf-core/test-datasets/eager/reference/Mammoth/Mammoth_MT_Krause.fasta
```

The files belong to the test data of [nf-core/eager](https://github.com/nf-core/test-datasets/tree/eager).

## Count

```sh
damageprofiler-rs profile -i mammoth.bam -r mammoth.fasta -o results
```

```text
1197 of 9892 records counted; 13 files written to results
  8695 left out: unmapped
```

Most reads of this file are not mapped and are left out. `-r` is the reference that the reads were mapped to. It can be left out if the reads have `MD` tags, as those of `bwa` do; with it, the bases next to the molecules are counted too.

```sh
ls results results/plots
```

```text
results:
composition.tsv
counts.tsv
damageprofiler-rs.json
edit_distance.tsv
frequencies.tsv
identity.tsv
lengths.tsv
plots
report.html
strata.tsv

results/plots:
damage.svg
edit_distance.svg
identity.svg
lengths.svg
```

Open `results/report.html` in a browser for all of it on one page. It is a single file and can be sent to others.

![The report: numbers of the sample at the top, the damage at both ends below, then lengths, edit distances and identities](../images/screenshots/report.png)

## Is there damage?

![Substitution frequencies: C>T rises towards the 5' end, G>A towards the 3' end](../images/plots/damage.svg)

In a double-stranded library, damage is an excess of `C>T` at the 5' end and of `G>A` at the 3' end, falling off into the molecule. `frequencies.tsv` has both. These are the first five bases at the 5' end, with `C>T` in the third column:

```sh
awk -F '\t' '$2 == "end" || ($2 == "5p" && $3 <= 5)' results/frequencies.tsv | cut -f 2,3,13,14
```

```text
end	position	C>T	G>A
5p	1	0.1387900355871886	0.00510204081632653
5p	2	0.07017543859649122	0
5p	3	0.06896551724137931	0.010050251256281407
5p	4	0.05555555555555555	0
5p	5	0.034220532319391636	0.0111731843575419
```

And the last five at the 3' end, with `G>A` in the fourth:

```sh
awk -F '\t' '$2 == "end" || ($2 == "3p" && $3 <= 5)' results/frequencies.tsv | cut -f 2,3,13,14
```

```text
end	position	C>T	G>A
3p	1	0	0.15810276679841898
3p	2	0.004784688995215311	0.08823529411764706
3p	3	0.005050505050505051	0.0365296803652968
3p	4	0.00847457627118644	0.06763285024154589
3p	5	0.008888888888888889	0.03125
```

About 14 % of the `C`s at the first position are read as `T`, half as many at the second, and fewer still further in, while `G>A` stays near zero at that end. At the 3' end it is the other way round. That is the pattern of ancient DNA from a library without UDG treatment.

A modern sample shows neither. If only the very first base stands out and the other substitutions are as frequent there, suspect the adapters or the mapping and not damage.

## How sure is it?

With few reads, a frequency can be high by chance. `fit` takes the summary file of `profile`, not the reads:

```sh
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results
cut -f 2,5-7,16 results/decay.tsv
```

```text
3 files written to results
reads	amplitude	amplitude_lower	amplitude_upper	p_value
1197	0.118826	0.0944164	0.146662	2.51058e-31
```

`amplitude` is how much more frequent damage is at the first base than far from the ends, with its 95 % interval. The p-value is that of the same data without any fall towards the inside. `fit.tsv` has the parameters of the damage model of Briggs et al. as mapDamage estimates them:

```sh
cut -f 3-6 results/fit.tsv
```

```text
parameter	estimate	lower	upper
theta	0.0101146	0.00735426	0.0134651
rho	0.303424	0.198784	0.464263
delta_d	0.0185665	0.00754328	0.027146
delta_s	0.391849	0.281078	0.576308
lambda	0.367503	0.241779	0.51883
```

`delta_s` is the share of damaged `C`s in the single-stranded overhangs, `delta_d` that in the double-stranded part, and `lambda` says how short the overhangs are. [Output of fit](../fit-output.md) explains the rest.

## Draw it again

`report` draws the plots and the report from the summary file, for instance with the same scale for several samples:

```sh
damageprofiler-rs report -i results/damageprofiler-rs.json -o figures --ymax 0.3 --title "Mammoth JK2782"
```

## Next

- Quality filters, such as `--min-mapq 30 --min-baseq 20`: [Filters](../profile-output.md#filters)
- Your library had UDG treatment or was single-stranded: [UDG and single-stranded libraries](library-types.md)
- All columns of all files: [Output of profile](../profile-output.md)
