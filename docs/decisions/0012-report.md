# 0012: One HTML file with the numbers and plots of all reads and of the groups

| | |
| --- | --- |
| Status | Accepted on 2026-12-20 |
| Issue | M3-04 |
| Question | [PLAN.md](../../PLAN.md), milestone M3: "Self-contained HTML report with a stratum browser". OP-12: "The HTML report takes the GUI's role". Section 6 lists `report.html` among the files of `profile`. [0010](0010-plots.md): "The HTML report of M3-04 is the place to look at groups" |
| Code | `ProfileReport::html` in [`profile/report.rs`](../../crates/damageprofiler-core/src/profile/report.rs) with [`report.css`](../../crates/damageprofiler-core/src/profile/report.css) and [`report.js`](../../crates/damageprofiler-core/src/profile/report.js); `svg_with_ids` in [`drawing.rs`](../../crates/damageprofiler-core/src/plot/drawing.rs); the options in [`profile.rs` of the binary](../../crates/damageprofiler-rs/src/profile.rs) |
| Evidence | [`tests/report.rs`](../../crates/damageprofiler-rs/tests/report.rs), [`tests/plots.rs`](../../crates/damageprofiler-rs/tests/plots.rs), the unit tests in `report.rs` |

## Decision

- **One file that loads nothing.** `profile` writes `report.html` next to the tables. Its styles, its plots and its script are part of the file; it has no link to anything outside it, so it opens from a mail, an archive or a folder without network, and nothing is fetched when it is opened. The DamageProfiler GUI showed the plots of one run in a window; this page shows them and more, and can be kept.
- **The plots are drawn by this tool, not by the script.** The page holds the SVG of `plots/`, drawn by the same code with the same options, so the report shows what the files show and is the same file on every platform ([0008](0008-determinism.md)). The script computes nothing. Three plots on one page, and those of a hundred groups, would share the ids of their titles and clip paths, so in the page every id of a plot starts with `damage-`, `lengths-` or `distances-`; the files in `plots/` keep theirs.
- **What a view shows**: the reads used, the `C>T` frequency at the first base of the 5' end and the `G>A` frequency at the last base of the 3' end, where damage is highest, the median and mean read length, the three plots, and the frequencies of both curves at each position shown as a table, folded away, for those who cannot see the plot and those who want the digits. More numbers are in the tables.
- **The groups as a table, and a view per group.** With `--by`, a table lists the groups that the tables have, with their numbers. A click on a group puts its view in place of that of all reads. The views wait in `<template>` elements, which a browser does not render, and the script copies one into the page; without the script, the page shows all reads. The address gets `#view-N`, so the back button and a link work; `N` is the group's place in the tables, counted from 1, and 0 is all reads. No element has the id `view-N`: a browser scrolls to an element that the address names, and Chrome then took the focus away from the heading of the view in 6 of 6 runs, and left the page where it was, below the table. The templates are `template-N`.
- **At most 100 groups drawn and 1,000 listed, those with the most reads** *(yours)*. The plots of a group take 25 to 30 kB, so a run by contig on a large assembly would otherwise write a page of gigabytes, and a table of a million rows makes a browser slow. The groups with the most reads are those whose plots say most. Groups with as many reads are taken in the order of the tables. The page says when groups are left out and that `strata.tsv` lists all.
- **Sorting and filtering** in the browser: a click on a heading sorts by that column, numbers from the highest, names in natural order (`2` before `10`), a second click the other way round, empty values last. A field filters the rows by name. These do not change what is drawn.
- **The plot options draw the report too, and `--no-report` leaves it out** *(yours)*. `--plot-positions`, `--ymax` and `--title` apply to the plots of the report and to the title of the page. [0010](0010-plots.md) made them an error together with `--no-plots`; now that the report draws plots, that is an error only when `--no-report` is given as well and nothing is drawn.
- **A page that is also XML.** The file is HTML that is well-formed XML: the styles and the script sit in CDATA sections behind comment markers, so that a browser reads them as HTML and the tests read the whole page with an XML parser, as they read the plots. A program could do the same; the summary file is the better source for numbers.
- **No date, the input as given.** Like every other file, the page holds the version of this tool, the input and the reference file of `-r` as they were given on the command line, as the summary file does, and no date or output folder.
- **Light colours only, and pages to print** *(yours)*. The plots are drawn on white, so a dark page would put white boxes on it or need the plots drawn twice. When printed, the page leaves out the table of groups, the folded table and the filter, and shows the view on screen.
- **For screen readers and keyboards**: the views have a heading, which gets the focus when a group is chosen, so that the page moves up to it; tables have header cells for their rows and columns; the sorted column says so with `aria-sort` and the chosen group with `aria-current`; the plots have a title and a description of what they show and their scale.
- **No library.** The script is about 100 lines and the styles about 170, written for this page. They need a browser of the last few years (`template`, `replaceChildren`, `localeCompare` with numeric order).

## What the tests check

[`tests/report.rs`](../../crates/damageprofiler-rs/tests/report.rs) reads the page as XML (`roxmltree`, as in [0010](0010-plots.md)) and puts it against the other files of the same run:

- **It loads nothing**: no element that loads a file, no link other than to a view, no address in an attribute, no `url(` or `@import` in the styles, no `fetch`, `XMLHttpRequest`, dynamic `import` or `eval` in the script. It holds neither the output folder nor anything that looks like a date.
- **All reads**: the three plots in the page are the files of `plots/`, byte for byte once the prefixes of the ids are taken out; the four tiles are the numbers of `counts.tsv`, `frequencies.tsv` and `lengths.tsv`; the folded table has the frequencies of both curves at each of the 25 positions.
- **The records**: the numbers read, left out for each flag, skipped for each reason and used are those of the summary file, on `flags.sam`, which has reads that are left out.
- **Every group**: on `prefix_refs.sam --by reference`, a row per group of `strata.tsv` in its order, with its numbers; a view per group, whose plots are those of a run with `--references` on that sequence alone and the group's name in the title.
- **The limits**: with 105 read groups, every group has its row and the 100 with the most reads, ties in the order of the tables, have a link and a view; the share of a group is of the reads used, not of the records. With more than 1,000 groups, the table lists the 1,000 with the most reads.
- **Names as text**: a read group named `a<b>&"c'd` and a title with `<`, `&`, `"` and `'` appear as text in the headings, rows, plots and title of the page.
- **The options**: `--no-plots` with `--ymax`, `--plot-positions` and `--title` writes the report with those plots and no `plots/`; `--no-report` writes no report; both together with one of the three options are an error with exit code 1 ([`tests/plots.rs`](../../crates/damageprofiler-rs/tests/plots.rs)).
- **No reads**: the page is written, with dashes for the frequencies and lengths.

Eleven mistakes planted in the code each fail a test: the view of a group drawn from all reads, the `C>T` tile taken from the 3' end, the first groups instead of those with the most reads, the cap of the table left out, a name not escaped in its row, the plots without prefixes on their ids, the share taken of the records, the plots of a group without its name, the views numbered from 0, the mean in place of the median, and the folded table with every position counted instead of those shown.

That the script runs is not part of the tests, which would need a browser. In Chrome without a window, the views were switched through the address and by a click on a link from the bottom of the page, after which the heading of the view had the focus and the page was at its top; the table was sorted by every column both ways, and the rows filtered by name; the reports of `jk2067` with `--by reference` were looked at as screenshots.

`cargo xtask determinism` lists one more file in each of the 176 runs of `profile`, and the message "11 files written" in place of "10"; every other file is the same as before. An x86_64 build under Rosetta 2 gives the same list as arm64. With 76 groups of `jk2067` by reference sequence, the report is 2 MB and the run took 20 ms longer than with `--no-report`.

## Not done

- **The `report` command**, which draws the report again from the summary file: M3-05.
- **Several samples on one page.** MultiQC is the tool for that; M3-07 checks that its module reads the files of `legacy`.
- **Plots that answer the pointer** beyond the browser's own display of the `<title>` of each line and column.
