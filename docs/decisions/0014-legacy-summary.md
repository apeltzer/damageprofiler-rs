# 0014: The summary of several species, `<input>_summary.pdf`

| | |
| --- | --- |
| Status | Accepted on 2026-12-20 |
| Issue | M3-06 |
| Question | [PLAN.md](../../PLAN.md), milestone M3: "Multi-reference summary replacing `<input>_summary.pdf`". [0011](0011-legacy-plots.md): the plot files are a replacement in function, not a copy of the drawing |
| Code | `summary_name`, `summary_pdf` and `LegacyReport::summary_page` in [`legacy.rs`](../../crates/damageprofiler-core/src/legacy.rs); [`plot/summary.rs`](../../crates/damageprofiler-core/src/plot/summary.rs); `Drawing::page` in [`drawing.rs`](../../crates/damageprofiler-core/src/plot/drawing.rs); the run in [`legacy.rs` of the binary](../../crates/damageprofiler-rs/src/legacy.rs) |
| Evidence | The summary tests in [`tests/legacy_plots.rs`](../../crates/damageprofiler-rs/tests/legacy_plots.rs), the names in [`tests/legacy.rs`](../../crates/damageprofiler-rs/tests/legacy.rs), the two-species run of [`tests/threads.rs`](../../crates/damageprofiler-rs/tests/threads.rs), the runs `jk2067-species-list` and `jk2067-species-file` of `cargo xtask differential` |

## What DamageProfiler 1.1 writes

With `-s` or `-sf` and more than one name, DamageProfiler 1.1 writes `<input>_summary.pdf` beside the folders of the names, where `<input>` is the input's file name (`MetagenomicOutput.java`, called from `StartCalculations.java`). Its pages are A4 portrait. The first has the title "Summary of damage patterns", the file name and the names as given under "Considered species". Then each name has a page with "Results for" the name, "Number of mapped reads", which is the number of reads used, and four charts: the damage at the 5' end and at the 3' end in the top row, the edit distances and the lengths of both strands below.

The source shows four things that are not what a reader of the file would expect:

- The pages of the names are in the order of a `HashMap` of the names, not in the order they were given.
- On those pages, spaces in a name are replaced with `_`, but not on the first page.
- A name without reads gets no charts of its own: the charts of the name before it are drawn again on its page, under its name.
- A name given twice is run twice and has one page.

## Decision

- **The same file under the same name, written in the same cases**: `<input>_summary.pdf` in the output folder, with `-s` or `-sf` and more than one name, counted the way DamageProfiler 1.1 counts them, so a name given twice counts twice. With one name, or none, there is no summary. Pipelines that look for the file find it.
- **First the overview, then a page per name, in the order of the list.** The order the names were given in is the one the user chose; hash order is no order at all. A name given twice has one row and one page.
- **The overview is a table, not a list.** Each row has the reads used on that reference sequence, their share of all records, the `C>T` frequency at the first base of the 5' end, the `G>A` frequency at the last base of the 3' end, and the name. These numbers let you compare the references in a metagenomic screen without turning pages. A frequency where no read had a `C` (or `G`) at that base is a dash, as in `report.html` ([0012](0012-report.md)). The frequencies have three decimals and are those of the first row of `5p_freq_misincorporations.txt` and `3p_freq_misincorporations.txt` of the name's folder. The overview takes 28 rows to a page and as many pages as needed. It says how many reference sequences follow and, when it takes several pages, which page of the list this is.
- **A page per name**: "Results for" the name, the reads used out of all records, as in the subtitles of the plots, and the four plots in DamageProfiler 1.1's places: 5' damage top left, 3' damage top right, edit distances bottom left, lengths of both strands bottom right. The plots are the drawings of the files in the name's folder, `DamagePlot_five_prime.svg` and so on, with the same options. The page shows the same numbers as the folder, because they are the same drawings.
- **Names as given**, on every page. The SAM specification allows no spaces in reference names, so a name with one has no reads anyway.
- **A name without reads gets a row of zeros and a page with its own empty plots**, the plots of its folder, which `legacy` writes with zeros (D-11). It does not get the plots of another name.
- **Pages of 1440 by 920 points**, two plots of 720 by 420 side by side with a header above, instead of A4 portrait with the plots shrunk to a quarter of the page each. The plots keep their size and their text stays readable. A printer fits the page to the paper. The document title is "Summary of damage patterns, `<input>`".
- **PDF only**, from the same writer as the other plot files ([0011](0011-legacy-plots.md)): Helvetica, no date, the same bytes on every platform and with any number of threads. The pages of the names are kept until the last folder has been written, about 70 kB each: a list of a thousand names on `basic.sam` took 73 MB, two names 6 MB, and the summary of the thousand is 17 MB.
- **Standard error says where it went**: "summary of N reference sequences written to …", after the lines of the folders.

## What the tests check

- **The name and the place**: in the 30 recorded cases in which the Java tool wrote its tables, the plot files, the summary included, have the names and folders that `files_written` of the Java tool's `provenance.json` lists; four of them have a summary. `cargo xtask differential` compares the names in its two runs with species lists on `JK2067.bam`.
- **The overview** of `-s ref10,ref1` on `prefix_refs.sam`, of `-sf species.txt` on `two_refs.sam`, of `-s ref1,absent,ref1` on `basic.sam`, and of 30 names, 28 of them without reads: the pages and their size, the title, the column headers, the names in the order of the list over two pages, and for each row the reads used against `lgdistribution.txt`, the share of the records, and the two frequencies against the frequency tables. Whether the frequency is a dash is checked against the reference bases at that position in `misincorporation.txt`. The reads of `basic.sam` are damaged, with frequencies of 0.308 and 0.500 at the two ends; the other inputs have none at the first base.
- **The page of each name** shows the texts of `DamagePlot_five_prime.svg`, `DamagePlot_three_prime.svg`, `edit_distance.pdf` and the first page of `Length_plot.pdf` of its folder, in that order, after its name and reads. A unit test moves every kind of mark of a drawing onto a page and checks where each ends up.
- **No summary** with one name in `-s`, one line in `-sf`, or no names. A summary with one page for `-s ref1,ref1`. The plot files of a folder are the same with and without a summary.
- **The same file with 1, 2 and 16 threads**, in the run of `tests/threads.rs` with two names.

Sixteen mistakes planted in the code each fail a test. Among them: a summary only for more than two names, a page for each time a name is given, the `C>T` frequency of the 3' end, a missing dash, the plot of separated strands in place of combined, 27 rows to a page, the two ends swapped, the whole path in the file name, two decimals, the rows of the first page repeated on the second, the overview last, the records as reads used, marks that do not move with their plot, and the pages of the names left out.

`cargo xtask determinism` lists one more file than before, the summary of its run with `-s chrB,chrA`, whose message on standard error changed too; no other file changed. The list is the same for an x86_64 build under Rosetta 2. The pages were looked at as images, rendered with poppler.

## Not done

- **A summary in `profile`**: `report.html` shows every group of `--by reference` with its numbers and plots, so the PDF stays with `legacy`.
- **Plots in the overview**, such as the `C>T` frequency of every name as one chart. The table gives the numbers. A chart can come later if one is asked for.
