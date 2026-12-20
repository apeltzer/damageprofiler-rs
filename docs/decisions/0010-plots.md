# 0010: Three SVG plots of all reads, written by own code

| | |
| --- | --- |
| Status | Accepted on 2026-12-19. With the report, `--no-plots` together with the plot options is an error only with `--no-report` as well ([0012](0012-report.md)) |
| Issue | M3-02 |
| Question | [PLAN.md](../../PLAN.md), milestone M3: "SVG plots: damage at both ends, length, edit distance; fixed-axis options". The table of libraries: "Own SVG writer or `plotters`; `svg2pdf` for PDF … Decided in M3-02". Section 7 lists `--no-plots`, `--plot-positions`, `--ymax` and `--title` for `profile` |
| Code | [`plot.rs`](../../crates/damageprofiler-core/src/plot.rs), `ProfileReport::plots` in [`profile.rs`](../../crates/damageprofiler-core/src/profile.rs), the options in [`profile.rs` of the binary](../../crates/damageprofiler-rs/src/profile.rs) |
| Evidence | [`tests/plots.rs`](../../crates/damageprofiler-rs/tests/plots.rs), the unit tests in `plot.rs` |

## Decision

- **Own code, no plotting crate.** The plots are lines, columns with rounded tops and text. Own code decides every number in the files: a coordinate has two decimals at most and comes from additions, multiplications and divisions, so that a plot is the same file on every platform, like the tables ([0008](0008-determinism.md)). It adds no crate. `plotters` was not tried. The PDF files of `legacy` (M3-03) will need a converter such as `svg2pdf`.
- **Three files in `plots/`**: `damage.svg`, `lengths.svg` and `edit_distance.svg`, 720 by 420 pixels. In a folder of their own they do not mix with the tables, which other programs look for by name.
- **One damage plot for both ends**, side by side on one scale. The 3' end has position 1 at its right edge, so that both ends of the molecule face outwards; DamageProfiler 1.1 also draws the 3' end with position 1 on the right, labelled -25 to -1, but as a file of its own. On one scale, the damage of both ends can be compared at a glance.
- **Colours as in DamageProfiler 1.1**: `C>T` red and `G>A` blue, the colours of its SVG files. The ten other substitutions are thin grey lines, so that the two damage curves stand out. The red `#ec4647` and blue `#257de0` pass the checks for colour vision deficiency, lightness and contrast against white of the palette script used to choose them. A legend names the three kinds of line.
- **Insertions and deletions are not drawn.** DamageProfiler 1.1 draws them as two more lines. Their counts are in `counts.tsv`, under the symbol `-`.
- **Lengths of both strands together**, as columns. DamageProfiler 1.1 draws a second length plot with the strands apart; the strands are in `lengths.tsv`.
- **The axis fits the data unless `--ymax` is given** *(yours)*. It ends at the first tick at or above the highest frequency shown. DamageProfiler 1.1 draws to 0.4 unless `-yaxis_dp_max` says otherwise, which leaves 1 % damage, as in `jk2067`, as a flat line at the bottom. `--ymax` takes a frequency above 0 and at most 1; a curve above it is cut off at the top edge. A value between two ticks stays the top of the axis, and the description of the plot names it.
- **`--plot-positions`**: 25 positions from each end, the default of DamageProfiler's `-t`, or the window if it is smaller. More positions than counted is an error on the command line, with exit code 1, before the input is read.
- **`--title`**: the file name of the input unless given, as DamageProfiler's `-title`; `standard input` for `-i -`. The subtitle says how many reads were counted.
- **All reads only** *(yours)*. The groups of `--by` are not plotted: a run with hundreds of groups would write hundreds of files. The HTML report of M3-04 is the place to look at groups.
- **Static images.** Text is SVG text in the system font: it can be searched and edited, and a screen reader reads the title and a description of what the plot shows and its scale. Each line and column has an SVG `<title>`, its name or its count, which most browsers show when the pointer rests on it. Fonts differ between systems, so a plot can look slightly different from one viewer to the next; the file is the same.

## What the tests check

[`tests/plots.rs`](../../crates/damageprofiler-rs/tests/plots.rs) reads the plots as XML (crate `roxmltree` 0.21.3, MIT or Apache-2.0, a dependency of the tests only) and puts their marks against the tables of the same run:

- **Every point of every curve is its frequency**: for both ends and all twelve substitutions, one point for each position that has a frequency in `frequencies.tsv`, in order from the outer edge of the panel, at the height of the frequency to within the rounding to two decimals. This holds with the axis from the data, with `--ymax 0.3`, with a top between ticks and with a top far below the data, where the curves are cut off.
- **A position without a frequency is a gap**, with a window of 200 positions on reads that are shorter.
- **Every column is its count**: one column for each length of `lengths.tsv`, both strands summed, and for each edit distance of `edit_distance.tsv`, in order, with heights in proportion to the counts.
- **The options**: the positions shown, the tick labels, a title with `<`, `&`, `"` and `'`, `standard input`, `--no-plots` (no folder, and "7 files written"), and ten wrong uses that end with exit code 1 and write nothing: `--no-plots` with each of the other three options, `--ymax` of 0, above 1, below 0, `NaN` or not a number, `--plot-positions 0` and more positions than the window.
- **No reads**: the plots are written, without curves or columns, and the histograms say "No reads".

Seven mistakes planted in the drawing code each fail a test: a curve one pixel lower, a missing value drawn as 0, the 3' end not mirrored, the last position left out, a column one pixel short, columns of one read left out, a title not escaped.

The plots of `jk2782-mammoth-mt`, `jk2067` and `hg00096-chr20` were looked at as images, with the axis from the data and with `--ymax` below the highest frequency.

## Not done

- **Plots of the groups**: the report (M3-04).
- **The plot files of `legacy`** under the names of DamageProfiler 1.1, the PDF files among them, and its options `-title`, `-yaxis_dp_max` and the five colours: M3-03.
- **Pointer interaction** beyond the browser's own display of `<title>`: the report.
