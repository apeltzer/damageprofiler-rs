# Output of `damageprofiler-rs trim`

```sh
damageprofiler-rs trim -i sample.bam -o masked.bam --treatment half
damageprofiler-rs trim -i sample.bam -o masked.bam --length-5p 7 --length-3p 3
damageprofiler-rs trim -i sample.bam -o masked.bam --profile results/damageprofiler-rs.json --max-frequency 0.01
```

takes the bases at the ends of the molecules, where the damage is, out of the way of a variant caller. It does what `trimBam` of bamUtil does, and with `--only-damage` what pmd-mask is for.

## How far

For each end, the first of these that is given counts:

1. `--length-5p` and `--length-3p`, in bases. With only one of them and none of the others, the other end is left alone.
2. `--profile`, the summary file of `profile`: all positions before the first whose frequency of damage is `--max-frequency` or less, 0.01 unless given. If the damage does not fall that far within the positions of the file, the run ends with an error that gives the lowest frequency.
3. `--treatment`: 10 bases at each end after `none`, 2 after `half`. After `full` there is damage at methylated bases only, wherever they are, so lengths have to be given.

The damage of `--profile` is `C>T` at the 5' end, and at the 3' end `G>A`, or `C>T` with `--library ss`. The kind of library is that of the file unless given.

## What happens to the bases

| Option | Effect |
| --- | --- |
| none | They become `N` with quality 0. The alignment stays. |
| `--only-damage` | Only bases that damage can have changed become `N` with quality 0: those aligned to a reference `C` at the 5' end, and to a `G`, or a `C` with `--library ss`, at the 3' end, whatever base the read has. After UDG, those in CpG context, and after `half` the first and last base in any context. `--profile` then looks at the damage of these bases. Needs `MD` tags or `-r`. |
| `--soft-clip` | They are soft-clipped. An insertion, deletion or skipped region that would be outermost goes with them. |

After `--soft-clip` reads begin at other positions. The header no longer says that the file is sorted, so **sort it again**, and for pairs run `samtools fixmate` first: the fields about the mate and the template length are not changed. A read without an aligned base left is unmapped and stays in the file.

The `MD` and `NM` tags are those of the read as it is written, with an `N` as a mismatch, as `samtools calmd` has it. Where the reference bases are not known they are removed, and standard error says for how many reads. Other tags stay, also those that depend on the alignment, such as `AS`.

Every read of the input is written, in the same order, and the header gets a `@PG` line. Reads that are not mapped or have no bases stay as they were, and with `--only-damage` also those that run past the end of their reference sequence or have an `MD` tag that does not fit.

## Where the ends are

As in `profile`: clipped bases belong to the molecule, so of a read with two bases clipped and seven to trim, five more are trimmed. For a read on the reverse strand, the 5' end is on the right.

A read of a pair that was not merged is one end of its fragment: the 5' end of the first read is the 5' end of the fragment, that of the last read its 3' end. The other end of each read is inside the fragment and is not trimmed, unless the template length of a proper pair says that the read reaches the other end of the fragment.

## Compared with bamUtil

`--compat bamutil-1.0.15` gives the reads that `trimBam` of bamUtil 1.0.15 writes. All differences are listed in [deviations.md](deviations.md#bamutil-1015).

| `bam trimBam in.bam out.bam` | `trim -i in.bam -o out.bam` |
| --- | --- |
| `2` | `--length-5p 2 --length-3p 2` |
| `-L 7 -R 3` | `--length-5p 7 --length-3p 3` |
| `-c` | `--soft-clip` |
| `-i`, left and right as stored on both strands | not there |

## Compared with pmd-mask

pmd-mask reads mapDamage's `misincorporation.txt` and finds a length for each reference sequence and strand; `trim` finds one for each end from all reads together, in the summary file of `profile`. With the same lengths, `trim --only-damage` masks the same bases, except in two cases where pmd-mask 0.3.2 goes wrong ([deviations.md](deviations.md#pmd-mask-032)):

- **On the reverse strand it swaps the two lengths.** Where the damage reaches further at one end than at the other, it masks too much at one end and leaves damage at the other.
- In a read with an insertion it can miss bases at the 3' end.

pmd-mask reads the `misincorporation.txt` of `profile --emit mapdamage-2.2.3` as it reads mapDamage's.
