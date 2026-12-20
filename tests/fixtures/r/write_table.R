# Prints fractions the way mapDamage 2.2.3 writes 5pCtoT_freq.txt and
# 3pGtoA_freq.txt (write.mutation.table in mapdamage/Rscripts/mapDamage.R):
# a data frame of counts divided by counts, NA made 0, written by write.table
# with tabs and without quotes or row names. Run by `cargo xtask golden`
# inside the mapDamage container, so the result is that of the same R.
#
# Input: two whole numbers per line, separated by a tab.
# Output: the two numbers as given and the fraction as R writes it,
# separated by tabs.
args <- commandArgs(trailingOnly = TRUE)
pairs <- read.table(file = args[1], sep = "\t", header = FALSE,
                    colClasses = c("character", "character"))
tbl <- data.frame(a = pairs[, 1], b = pairs[, 2])
tbl$fraction <- as.numeric(tbl$a) / as.numeric(tbl$b)
tbl[is.na(tbl)] <- 0
write.table(tbl, row.names = FALSE, col.names = c("count", "of", "fraction"),
            sep = "\t", quote = FALSE, file = stdout())
