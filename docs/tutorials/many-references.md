# Many references

Reads of a metagenome are mapped to many genomes at once, and the question is which of them are ancient. This tutorial counts the damage of each reference in one run and tests each of them.

No small public metagenome is at hand, so the input is put together from three files: ancient mammoth reads, and two modern samples, one of them with few reads. The commands are those for thousands of references.

## Get the data

```sh
curl -L -o mammoth.bam https://raw.githubusercontent.com/nf-core/test-datasets/eager/testdata/Mammoth/bam/JK2782_TGGCCGATCAACGA_L008_R1_001.fastq.gz.tengrand.fq.combined.fq.mapped.bam
curl -L -o mammoth.fasta https://raw.githubusercontent.com/nf-core/test-datasets/eager/reference/Mammoth/Mammoth_MT_Krause.fasta
curl -L -o human.bam https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/homo_sapiens/illumina/bam/test.paired_end.sorted.bam
curl -L -o human.fasta https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/homo_sapiens/genome/genome.fasta
curl -L -o virus.bam https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/sarscov2/illumina/bam/test.paired_end.sorted.bam
curl -L -o virus.fasta https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/sarscov2/genome/genome.fasta
```

A mapper would have been given all references in one file and would have written one file of reads. Here both are joined afterwards, which needs samtools:

```sh
cat mammoth.fasta human.fasta virus.fasta > references.fasta
samtools merge -o mixed.bam mammoth.bam human.bam virus.bam
```

## Count each reference

```sh
damageprofiler-rs profile -i mixed.bam -r references.fasta -o results --by reference --min-reads-per-stratum 100
```

```text
7034 of 15736 records counted; 13 files written to results
  3 groups by reference; 3 with at least 100 reads in the tables
  8700 left out: unmapped
  2 left out: secondary
```

`--by reference` adds rows for each reference to every table, next to those of all reads. `--min-reads-per-stratum` keeps references with fewer reads out of the tables, which makes them much smaller for a real metagenome; they are still listed here:

```sh
cut -f 1,3 results/strata.tsv
```

```text
stratum	reads
all	7034
NC_007596.2	1197
chr22	5640
MT192765.1	197
```

The names are those of the FASTA file: `NC_007596.2` is the mammoth, `chr22` the modern human and `MT192765.1` the virus.

## Test each reference

```sh
damageprofiler-rs fit -i results/damageprofiler-rs.json -o results
cut -f 1,2,5-7,17 results/decay.tsv
```

```text
note: the data exclude no value of some parameter in 2 of 4 (all reads and 3 groups); its estimate is NA there
note: too few C>T and G>A at some position for nick frequencies from the data in 2 of 4 (all reads and 3 groups); they are fixed there: C>T at the 5' end, G>A at the 3' end
3 files written to results
stratum	reads	amplitude	amplitude_lower	amplitude_upper	q_value
all	7034	0.046324	0.0362236	0.0582606	NA
NC_007596.2	1197	0.118826	0.0944164	0.146662	7.53174e-31
chr22	5640	0.00100087	0	0.00515696	0.858233
MT192765.1	197	0.00243227	0	0.0361352	0.997354
```

The notes say that two of the sets show no damage to estimate; their `fit.tsv` lines have `NA`. In `decay.tsv`

- the mammoth has an amplitude well above zero and a tiny q-value: ancient;
- the modern human has thousands of reads and an amplitude near zero, with a narrow interval: no damage;
- the virus has an interval that is wider, since it has few reads, and includes zero: no sign of damage, but less certain.

The first line, of all reads together, shows damage as well, although most reads are modern. **Never judge a mixture by all its reads.**

`q_value` is the p-value adjusted for the number of references. To list the references with significant damage of at least 5 %:

```sh
awk -F '\t' 'NR > 1 && $17 != "NA" && $17 < 0.05 && $5 >= 0.05 {print $1}' results/decay.tsv
```

```text
NC_007596.2
```

## Only some references

`--references` counts the reads on named references only. If the file has an index, the others are not even read:

```sh
samtools index mixed.bam
damageprofiler-rs profile -i mixed.bam -r references.fasta -o mammoth --references NC_007596.2
```

```text
1197 of 1197 records in the selection counted; 13 files written to mammoth
  only the parts of the input that its index mixed.bam.bai names were read
```

## Next

- Groups by sample, library or read group, also combined: [Groups of reads](../profile-output.md#groups-of-reads)
- What `fit` writes for references with very few reads: [Too little data](../fit-output.md#too-little-data)
