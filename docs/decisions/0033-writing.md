# 0033: Writing SAM, BAM and CRAM

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M6-01 |
| Question | How `score`, `rescale` and `trim` write the reads they change, without changing anything else |
| Code | [`sink.rs`](../../crates/damageprofiler-core/src/sink.rs), [`tags.rs`](../../crates/damageprofiler-core/src/tags.rs), [`program.rs`](../../crates/damageprofiler-core/src/program.rs); `RawRecords::whole` and `AlignmentFile::header_text` in [`source.rs`](../../crates/damageprofiler-core/src/source.rs) |

## Decided

- **A record is the engine's record and its optional fields as BAM stores them.** A command changes the fields of the record or sets a tag, and the rest is written as it was. Counting reads three tags as before and pays nothing for this.
- **The header stays text.** noodles would parse it and write it sorted by kind of line. Here every line keeps its place, and `@PG` is added at the end.
- **`@PG` as samtools has it:** `ID`, `PN`, `PP`, `VN`, `CL`. An `ID` that is taken gets a number. Where a merged file has several chains of programs, each gets a line.
- **SAM and BAM are written here, CRAM by noodles**, as version 3.0. A second CRAM writer would be much work, and noodles' passed the checks below.
- **The output must not be the input**, also under another name of the same path.
- **CRAM stores `MD` and `NM` if the record has them.** samtools leaves them out and makes them up when reading, which loses their place among the fields and lowercase letters. Files are a little larger for it.
- **A read from a CRAM file without `MD` and `NM` gets them**, by the rules of samtools, if the reference was given. Tools such as PMDtools need `MD`, and samtools would give it to them.

## What is not as in the input

| What | Why |
| --- | --- |
| Lowercase bases of SAM text become uppercase, `.` becomes `N` | BAM has no other; samtools does the same |
| Numbers in SAM text have six significant digits, whole numbers of BAM the smallest type that holds them when they come from SAM | As samtools |
| In CRAM, `=` and `X` become `M`, and `RG` is the last field | The format has no place for either; as with samtools |
| An unmapped read from CRAM has mapping quality 0 | CRAM does not store it; as with samtools |
| A quality above 93 is written as `~` in SAM text | SAM has no letter for it; samtools writes a byte that is not one. BAM keeps the number |

**Not possible:** an aligned read without bases (`*`), as some mappers write secondary alignments, in CRAM. noodles does not provide for it. It is an error that names the read and the other two formats.

## Checked

- **SAM and BAM against samtools 1.25.** BAM made from the SAM fixtures and from the BAM fixtures has the same bytes as that of samtools once unpacked. `fields.sam` has every type of an optional field, every CIGAR operation, reads without bases, qualities, name or place, and positions beyond the bins of the index. 70,001 CIGAR operations were compared too.
- **Every fixture in every format, read by samtools.** All SAM, BAM and CRAM fixtures with a known reference were written in all formats, and `samtools view` gave the records of the input, but for the points above.
- **Real data:** 5,644 modern reads (bwa mem), RNA (STAR), SARS-CoV-2 (minimap2) and the downsampled JK2067, the last without CRAM. In CRAM `RG` moved to the end in the first and third, and it does in samtools' CRAM of the same reads.
- **Same bytes** for zero, three and four packing threads, and for CRAM in repeated runs.
- **Speed:** a tenth of the reads of `HG00096.chrom20`, 36 MB of BAM to BAM: 0.82 s on one thread, as `samtools view -b`, and 0.18 s with four threads that pack.

## Alternatives

- **BAM bytes passed through, with edits in place.** Quicker for `rescale`, which changes qualities only, but `trim` changes the CIGAR string and so the length and the bin, and SAM and CRAM input would need the conversion anyway.
- **An index next to the output.** Not written; `samtools index` does it. It can come with the commands if it is missed.
