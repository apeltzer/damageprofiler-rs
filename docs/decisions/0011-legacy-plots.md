# 0011: The plot files of `legacy`, drawn by own code as SVG and PDF

| | |
| --- | --- |
| Status | Accepted on 2026-12-20. The summary of several species followed with M3-06 ([0014](0014-legacy-summary.md)) |
| Issue | M3-03 |
| Question | [PLAN.md](../../PLAN.md), milestone M3: "Legacy plot files under the Java file names, including PDF". OP-12: "Same file names and content without pixel identity". The table of libraries: "Own SVG writer; `svg2pdf` for PDF … The PDF files of M3-03 still need a converter". Section 7: `-title`, `-yaxis_dp_max` and the five colour options are accepted and reported as without effect until the plots exist |
| Code | `PLOT_FILES`, `PlotSettings` and `LegacyReport::plots` in [`legacy.rs`](../../crates/damageprofiler-core/src/legacy.rs); [`plot.rs`](../../crates/damageprofiler-core/src/plot.rs) with [`colour.rs`](../../crates/damageprofiler-core/src/plot/colour.rs), [`drawing.rs`](../../crates/damageprofiler-core/src/plot/drawing.rs) and [`pdf.rs`](../../crates/damageprofiler-core/src/plot/pdf.rs); the options in [`legacy.rs` of the binary](../../crates/damageprofiler-rs/src/legacy.rs) |
| Evidence | [`tests/legacy_plots.rs`](../../crates/damageprofiler-rs/tests/legacy_plots.rs), the names in [`tests/legacy.rs`](../../crates/damageprofiler-rs/tests/legacy.rs), [`tests/colours_against_java.rs`](../../crates/damageprofiler-core/tests/colours_against_java.rs) with the recording `tests/golden/java11/colours`, the unit tests of the four modules |

## Decision

- **A replacement in function, not a copy of the drawing.** `legacy` writes the eight plot files of DamageProfiler 1.1 under its names, in every folder that gets tables, so that pipelines and people find them where they look. The files show the numbers the Java tool's plots show. They are drawn in the style of the plots of `profile` ([0010](0010-plots.md)), not in JFreeChart's: matching another program's rendering would be work on fonts, margins and tick rules that tells nobody anything about their sample.
- **The files**:

  | File | What it shows |
  | --- | --- |
  | `DamagePlot_five_prime.svg`, `DamagePlot_three_prime.svg` | Frequencies of `C>T`, `G>A`, insertions, deletions and the ten other substitutions at positions 1 to `-t` from one end |
  | `DamagePlot.pdf` | Both ends side by side on one page, on one scale |
  | `Length_plot_combined_data.svg` | A column per read length, both strands together |
  | `Length_plot_forward_reverse_separated.svg` | A panel per strand, on one scale |
  | `Length_plot.pdf` | The two length plots, a page each |
  | `edit_distance.svg`, `edit_distance.pdf` | A column per edit distance |

- **The numbers are those of the tables.** The curves are the frequencies of `5p_freq_misincorporations.txt` and `3p_freq_misincorporations.txt` before they are rounded to six decimals. Insertions are the column `->ACGT` and deletions `ACGT>-`, the sums over the four bases that DamageProfiler 1.1 draws too; deleted bases are not counted in `legacy` (D-06), so the deletion curve stays at 0, as it does in the Java tool's plot. The lengths are those of `lgdistribution.txt`. The edit distances are those of the reads, which is what the Java tool's plot shows; its `editDistance.txt` has a zero for every distance (D-01), and the table of `--compat fixed` has the numbers drawn. What is counted is the same in both modes, so the plots are too.
- **Every 3' curve has position 1 at the right edge.** DamageProfiler 1.1 turns the substitution curves of the 3' end round but not those of insertions and deletions, which then run the wrong way (D-13).
- **A column per value.** The Java tool sorts lengths and edit distances into histogram bins. A column per length and per distance needs no bin width and shows every value the table has.
- **The subtitle says how many reads were used, of how many records**: "1,197 reads used, 12.1 % of 9,892 records", and with `-s` or `-sf` "… reads on ref1 used, …". DamageProfiler 1.1 heads its PDF pages with the same two numbers. The records are all records of the file, mapped or not; the percentage is rounded half up from whole numbers.
- **Options**:
  - `-title`: the title of every plot and of the PDF files. Unless given, the input's file name without its last extension, as in DamageProfiler 1.1.
  - `-yaxis_dp_max`: the top of the frequency axis, 0.4 unless given, the Java tool's default. `0` fits the axis to the highest frequency of both ends: it ends at the first tick at or above it. Both single-end plots have the same axis, as in the Java tool, which takes the higher of the two. The axis ends at the value given; the Java tool adds 0.015 above it. A curve above the top is cut off at the edge. A negative number, `NaN`, infinity or text is an error on the command line, with exit code 1, before the input is read.
  - `-sslib`: the `G>A` line is drawn thin, one pixel instead of two, as in the Java tool. Nothing else changes.
  - `-color_c_t`, `-color_g_a`, `-color_insertions`, `-color_deletions`, `-color_other`: a hexadecimal code, `#rrggbb`, `rrggbb` or `#rgb` in either case, or one of the 147 colour names of CSS such as `darkred`. The defaults are the Java tool's: red `#ff0000`, blue `#0000ff`, `#ff00ff`, green `#008000` and grey `#808080`.
- **Colour values that DamageProfiler does not document are refused.** Its help says "Color (HEX code)". It hands the value to JavaFX's `Color.web`, which also reads `rgb()`, `rgba()`, `hsl()` as if it were HSB, `hsla()`, `0x` prefixes, codes with transparency, `transparent`, and bare three-digit codes, which it expands in its own way (`255` becomes `#225555`). Such a value is an error here, with exit code 1 and a message that names the forms that work, rather than a colour nobody expected. What JavaFX makes of 245 values was recorded from the Java runtime in the pinned DamageProfiler container: every value accepted here gives the colour JavaFX gives, and every value refused is one of the forms above.
- **Own PDF writer** instead of `svg2pdf`. The plots are lines, rectangles, curves and text, which take a few PDF operators each. The file is PDF 1.4 with a page per plot, uncompressed content streams and the standard fonts Helvetica and Helvetica-Bold, which every PDF reader has, so no font is embedded; the Java tool's PDF files use standard fonts too. It is about 400 lines and adds no crate. `svg2pdf` would bring an SVG parser and text layout with fonts found on the system, which would make the bytes depend on the machine. Numbers have two decimals at most, colours four, and there is no date or file identifier, so a PDF file is the same on every platform and in every run ([0008](0008-determinism.md)).
- **Text widths from the font metrics.** The advance widths of Helvetica and Helvetica-Bold for the printable ASCII characters, from Adobe's Core 14 font metrics, place the legend entries and the right-aligned labels. The SVG files use the same widths, so legend entries are spaced alike in both formats; this moved the legend entries of the damage plot of `profile` by a few pixels. Characters of Latin-1 beyond ASCII are written in WinAnsiEncoding, other characters as `?`; the title in the document information is UTF-16 when it is not ASCII.
- **A page is the size of its plot**, 720 by 420 points, or 720 by 524 for the plot with a panel per strand, not A4 landscape as in the Java tool. There is nothing to scale and no margin; a printer fits the page to the paper.
- **Still not written**: `DamageProfiler.log` (D-14), and with several species the summary `<input>_summary.pdf`, which M3-06 replaces.

## What the tests check

- **The names**: in each of the 30 recorded cases in which the Java tool wrote its tables, the plot files have the names and folders of the Java tool's run, from `files_written` of its `provenance.json`, apart from the summary PDF. `cargo xtask differential` compares the names of the plot files of both tools in every run on real data.
- **Every point of every curve is its frequency**: for both ends, the twelve substitutions, insertions and deletions, one point per position from the outer edge, at the height of the value in the table to within the rounding of both files; with the default axis, `-yaxis_dp_max 0.3`, a top far below the data, `0` and `-t 10`, on `basic.sam` and on `indels.sam`, and in the folders of `-s ref10,ref1`.
- **Every column is its count**: lengths of both strands summed and per strand, in their panels; edit distances against `editDistance.txt` of `--compat fixed`. All eight files are the same in both modes.
- **The options**: `-title` with characters outside ASCII, parentheses, `&` and `<` in the SVG files and in both places of the PDF files; `-sslib` and the five colours as stroke and width of each curve, with names, `#abc`, `rrggbb` and upper case, and the defaults without them; nine wrong values that end with exit code 1 and write nothing.
- **The subtitle**: the share of used reads of all records on `flags.sam`, where some records are not used, and per species.
- **The PDF files**: header, the table of objects with the place of each, the length of each stream, the trailer, the two fonts, the page tree, the size of each page and the texts on it. `pdfinfo` and Ghostscript read the files without complaint; that was checked by hand and is not part of the tests.

Eight mistakes planted in the code each fail a test: the two ends swapped, the strands swapped, `-sslib` ignored, the table of objects one byte off, a negative `-yaxis_dp_max` accepted, the share taken of the used reads instead of the records, the axis fitted to each end alone, and deletions drawn as insertions.

`cargo xtask determinism` lists 2,168 more files than before, eight in each of 271 folders of `legacy`, and the same files on an x86_64 build under Rosetta 2 as on arm64. The plots of `jk2782-mammoth-mt` with `-sslib`, `-yaxis_dp_max 0` and a colour name were looked at as images, the PDF files rendered with poppler.

## Not done

- **The summary of several species**, `<input>_summary.pdf`: M3-06.
- **Fonts other than Helvetica** in the PDF files, which would have to be embedded, and characters outside Latin-1 there.
