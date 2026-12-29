# Finding ancient reads

A sample can be contaminated with modern DNA. The PMD score of a read says how much more likely its bases are if the molecule is ancient than if it is modern. Keeping only reads with a high score leaves mostly ancient ones.

## Get the data

```sh
curl -L -o mammoth.bam https://raw.githubusercontent.com/nf-core/test-datasets/eager/testdata/Mammoth/bam/JK2782_TGGCCGATCAACGA_L008_R1_001.fastq.gz.tengrand.fq.combined.fq.mapped.bam
curl -L -o mammoth.fasta https://raw.githubusercontent.com/nf-core/test-datasets/eager/reference/Mammoth/Mammoth_MT_Krause.fasta
```

## Score

```sh
damageprofiler-rs score -i mammoth.bam -r mammoth.fasta --table scores.tsv -o ancient.bam --threshold 3
```

```text
1197 of 9892 records scored; 188 written to ancient.bam
  8695 without a score: not mapped
```

`ancient.bam` has the reads with a score of 3 or more, the threshold commonly used, each with its score in the tag `DS`. `scores.tsv` has the scores of all reads. This is how they are spread:

```sh
awk -F '\t' 'NR > 1 && $5 != "NA" {if ($5 >= 3) high++; else if ($5 >= 0) middle++; else low++}
    END {print "3 and more:", high; print "0 to 3:", middle; print "below 0:", low}' scores.tsv
```

```text
3 and more: 188
0 to 3: 266
below 0: 743
```

Only a part of the reads passes, although this sample is ancient. Most ancient molecules have no damage that shows, so **a low score does not mean that a read is modern.** Filtering costs most of the data.

## Do not measure damage after filtering

The filter picks reads for having damage. Their damage is therefore higher than that of the sample:

```sh
damageprofiler-rs profile -i mammoth.bam -r mammoth.fasta -o before
damageprofiler-rs profile -i ancient.bam -r mammoth.fasta -o after
awk -F '\t' '$2 == "5p" && $3 == 1 {print FILENAME, $13}' before/frequencies.tsv after/frequencies.tsv
```

```text
1197 of 9892 records counted; 13 files written to before
  8695 left out: unmapped
188 of 188 records counted; 13 files written to after
before/frequencies.tsv 0.1387900355871886
after/frequencies.tsv 0.5909090909090909
```

A modern sample filtered in this way shows damage too. Decide on the damage of all reads whether a sample is ancient, and filter afterwards.

## In one pass

`profile` can score the reads while it counts, which saves reading a large file twice:

```sh
damageprofiler-rs profile -i mammoth.bam -r mammoth.fasta -o results --score-output ancient.bam --score-threshold 3
```

```text
1197 of 9892 records counted; 13 files written to results
  8695 left out: unmapped
1197 of 9892 records scored; 188 written to ancient.bam
  8695 without a score: not mapped
```

## Next

- For UDG-treated or single-stranded libraries give `--treatment` and `--library`: [Which bases count](../score-output.md#which-bases-count)
- The same scores as PMDtools, slips included: `--compat pmdtools-0.60`
