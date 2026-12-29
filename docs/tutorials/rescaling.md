# Rescaling base qualities

A variant caller takes a damaged `C` for a `T`. Rescaling lowers the qualities of the bases that may be damaged, so that the caller gives them less weight. It takes three steps, which mapDamage does in one: count, estimate, rescale.

## Get the data

```sh
curl -L -o mammoth.bam https://raw.githubusercontent.com/nf-core/test-datasets/eager/testdata/Mammoth/bam/JK2782_TGGCCGATCAACGA_L008_R1_001.fastq.gz.tengrand.fq.combined.fq.mapped.bam
curl -L -o mammoth.fasta https://raw.githubusercontent.com/nf-core/test-datasets/eager/reference/Mammoth/Mammoth_MT_Krause.fasta
```

## Count and estimate

```sh
damageprofiler-rs profile -i mammoth.bam -r mammoth.fasta -o results
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results --mcmc
```

```text
1197 of 9892 records counted; 13 files written to results
  8695 left out: unmapped
5 files written to results
```

`--mcmc` draws from the distribution of the model's parameters, as mapDamage does, and is needed for `correction.tsv`: the probability that a substitution at a position is damage and not a true difference.

```sh
awk 'NR == 1 || $3 <= 3' results/correction.tsv
```

```text
stratum	end	position	C>T	G>A
all	5p	1	0.979302	0.423849
all	5p	2	0.968299	0.510905
all	5p	3	0.953299	0.566803
all	3p	1	0.281173	0.976415
all	3p	2	0.659576	0.962748
all	3p	3	0.698722	0.944433
```

A `T` over a reference `C` at the first base is damage with a probability of 98 %. The draws are random but start from `--seed`, 0 unless given, so the same input gives the same file every time.

Look at the damage before you go on. If there is none, there is nothing to correct.

## Rescale

```sh
damageprofiler-rs rescale -i mammoth.bam -r mammoth.fasta -o rescaled.bam --correction results/correction.tsv
```

```text
1197 of 9892 records rescaled, 285 bases with a lower quality; written to rescaled.bam
  8695 left as they were: not mapped
```

All reads are written, in the same order. Only the qualities change, and each mapped read gets the tag `MR`, the number of damaged bases to expect in it. This is the read with the most. The first line has its qualities before, the second those after; `J` stands for 41 and `!` for 0:

```sh
read=$(samtools view -F 4 rescaled.bam | awk '{split($NF, tag, ":"); if (tag[3] > most) {most = tag[3]; name = $1}} END {print name}')
samtools view mammoth.bam | awk -v name="$read" '$1 == name {print $11}'
samtools view rescaled.bam | awk -v name="$read" '$1 == name {print $11; print $NF}'
```

```text
JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ
!!JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ!JJJ
MR:f:2.87147
```

## Rescale once only

Reads that were rescaled are refused, since their qualities would be lowered twice. Keep the original file, and rescale each library with its own `correction.tsv` before merging libraries.

## Rescale or trim?

Trimming with [`trim`](../trim-output.md) removes the ends whether a base is damaged or not. It is simpler and fits UDG-half libraries, where only the outermost bases are damaged. Rescaling keeps more data and suits libraries without UDG treatment.

## Next

- [Output of rescale](../rescale-output.md), also for how the result compares with mapDamage's
- [Decision 0029](../decisions/0029-correction-probabilities.md) on how the probabilities are computed
