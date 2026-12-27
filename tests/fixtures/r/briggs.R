# What mapDamage 2.2.3's statistics code computes on its way to the
# likelihood of its damage model, written at full precision for the tests of
# damageprofiler_core::briggs (M5-01).
#
# Usage: Rscript briggs.R
# The working directory holds misincorporation.txt and dnacomp_genome.csv.
#
# mapDamage's own functions are loaded from the package in this container:
# readMapDamData, joinFowAndRev and readBaseFreqs (data.R), getPmat,
# seqProbVecLambda and logLikAll with its compiled logLikFunOneBaseFast
# (function.R). The vector of nick frequencies is built by the statements of
# main.R, copied into nick_frequencies below, since main.R is a script and not
# a function. Every number is written with 17 significant digits, which gives
# a double back exactly.

suppressPackageStartupMessages({
    library(inline)
    library(Rcpp)
    library(RcppGSL)
    library(gam)
})

# The image has the package under python3.12 and under a link to it.
stats <- unique(normalizePath(Sys.glob("/usr/local/lib/python3*/site-packages/mapdamage/Rscripts/stats")))
stats <- paste(stats, "/", sep = "")
stopifnot(length(stats) == 1)
source(paste(stats, "function.R", sep = ""))
source(paste(stats, "data.R", sep = ""))

full <- function(x) paste(sprintf("%.17g", x), collapse = "\t")
put <- function(...) cat(paste(..., sep = "\t"), "\n", sep = "")

columns <- c("Pos", "A", "C", "G", "T",
             "A.C", "A.G", "A.T", "C.A", "C.G", "C.T",
             "G.A", "G.C", "G.T", "T.A", "T.C", "T.G")

# --seq-length, 12 unless given.
sub_length <- 12

fow_dat <- readMapDamData("./")
rev_dat <- readMapDamData("./", forward = 0)
data <- list(
    both = joinFowAndRev(fow_dat, rev_dat, sub_length),
    forward = fow_dat[1:sub_length, ],
    reverse = rev_dat[sub_length:1, ]
)
for (ends in names(data)) {
    for (i in seq_len(nrow(data[[ends]]))) {
        put("data", ends, full(data[[ends]][i, columns]))
    }
}

acgt <- readBaseFreqs("./")
put("acgt", full(acgt))

# The substitution matrix, row by row: HKY85 with the composition of the
# genome, and Jukes-Cantor (--jukes-cantor), whose frequencies are a quarter
# each and whose Rho stays 1.
matrices <- list()
for (theta in c(-log((-0.00396 / 3 + .25) * 4), 0.0013, 0.05, 1)) {
    for (rho in c(1, 0.5, 2.7)) {
        key <- paste("hky85", full(theta), full(rho), sep = "\t")
        matrices[[key]] <- getPmat(theta, rho, acgt)
        put("pmat", key, full(t(matrices[[key]])))
    }
    key <- paste("jukes-cantor", full(theta), full(1), sep = "\t")
    matrices[[key]] <- getPmat(theta, 1, c(0.25, 0.25, 0.25, 0.25))
    put("pmat", key, full(t(matrices[[key]])))
}

# The probability of a position being in an overhang: both ends (m is twice
# --seq-length), the 5' end alone (--forward) and the 3' end alone
# (--reverse); geometric with a dispersion of 1, negative binomial with
# --var-disp.
overhangs <- list(
    c(0.27, 1), c(0.6, 1), c(0.05, 1), c(0.3, 2.5), c(0.45, 0.4), c(1, 1), c(0, 1)
)
shapes <- list(both = c(2 * sub_length, 0, 0),
               forward = c(sub_length, 1, 0),
               reverse = c(sub_length, 0, 1))
for (o in overhangs) {
    for (shape in names(shapes)) {
        s <- shapes[[shape]]
        put("lambda", shape, full(o[1]), full(o[2]),
            full(seqProbVecLambda(o[1], o[2], s[1], s[2], s[3])))
    }
}

# The nick frequencies as main.R sets them, without --nu-samples (which
# mapDamage refuses to use in its posterior predictive step).
nick_frequencies <- function(dat, forward_only, reverse_only, ds_protocol,
                             fix_nu, use_raw_nick_freq) {
    m <- nrow(dat)
    if (!ds_protocol) {
        return(rep(1, nrow(dat)))
    } else if (fix_nu) {
        if (forward_only) {
            return(rep(1, nrow(dat)))
        } else if (reverse_only) {
            return(rep(0, nrow(dat)))
        } else {
            return(c(rep(1, nrow(dat) / 2), rep(0, nrow(dat) / 2)))
        }
    }
    te <- (dat[, "C.T"] / dat[, "C"]) / (dat[, "G.A"] / dat[, "G"] + dat[, "C.T"] / dat[, "C"])
    if (sum(is.na(te)) != 0) {
        if (forward_only) {
            nuVec <- rep(1, nrow(dat))
        } else if (reverse_only) {
            nuVec <- rep(0, nrow(dat))
        } else {
            nuVec <- c(rep(1, nrow(dat) / 2), rep(0, nrow(dat) / 2))
        }
        return(nuVec)
    }
    if (forward_only || reverse_only) {
        if (use_raw_nick_freq) {
            nuVec <- te
        } else {
            nuVec <- predict(gam(te ~ s(1:(m))))
        }
    } else {
        if (use_raw_nick_freq) {
            nuVec <- c(te[1:(m / 2)], te[(m / 2 + 1):m])
        } else {
            nuVec <- c(predict(gam(te[1:(m / 2)] ~ s(1:(m / 2)))),
                       predict(gam(te[(m / 2 + 1):m] ~ s(1:(m / 2)))))
        }
    }
    nuVec[nuVec > 1] <- 1
    nuVec[nuVec < 0] <- 0
    nuVec
}

# The default; --use-raw-nick-freq; --fix-nicks; --single-stranded.
nicks <- list(
    smoothed = list(ds_protocol = TRUE, fix_nu = FALSE, raw = FALSE),
    raw = list(ds_protocol = TRUE, fix_nu = FALSE, raw = TRUE),
    fixed = list(ds_protocol = TRUE, fix_nu = TRUE, raw = FALSE),
    single = list(ds_protocol = FALSE, fix_nu = FALSE, raw = FALSE)
)
nu <- list()
for (ends in names(data)) {
    flags <- c(ends == "forward", ends == "reverse")
    for (kind in names(nicks)) {
        k <- nicks[[kind]]
        v <- suppressWarnings(nick_frequencies(data[[ends]], flags[1], flags[2],
                                               k$ds_protocol, k$fix_nu, k$raw))
        nu[[paste(ends, kind)]] <- v
        put("nu", ends, kind, full(v))
    }
}

# The smoother of gam(y ~ s(x)) on the positions 1 to 12, as a matrix: each
# column is what it makes of a unit vector. Its trace is what gam's search
# for a smoothing parameter reached; the target is 5.
n <- sub_length
smoother <- sapply(1:n, function(k) {
    y <- rep(0, n)
    y[k] <- 1
    suppressWarnings(predict(gam(y ~ s(1:n))))
})
put("smoother", "trace", full(sum(diag(smoother))))
for (i in 1:n) {
    put("smoother", "row", full(smoother[i, ]))
}

# The log-likelihood of logLikAll, which mapDamage's sampler computes, on
# both ends with the nick frequencies it would use by default, and with each
# other kind; with the same overhangs at both ends and with --diff-hangs.
# A point is Theta, Rho, DeltaD, DeltaS, Lambda, LambdaRight, LambdaDisp;
# with --jukes-cantor, Rho stays at its start value, 1.
m <- 2 * sub_length
points <- list(
    c(0.0052963, 1, 0.0285, 0.269, 0.27, 0.27, 1),
    c(0.0013, 0.5, 0.01, 0.4, 0.3, 0.3, 1),
    c(0.05, 2.7, 0.05, 0.9, 0.6, 0.15, 1),
    c(0.0013, 1, 0.02, 0.35, 0.3, 0.3, 2.5),
    c(0.0052963, 1, 0, 0, 0.27, 0.27, 1),
    c(0.0052963, 1, 1.5, 0.269, 0.27, 0.27, 1)
)
for (p in points) {
    for (model in c("hky85", "jukes-cantor")) {
        if (model == "hky85") {
            q <- p
            pmat <- getPmat(q[1], q[2], acgt)
        } else {
            q <- replace(p, 2, 1)
            pmat <- getPmat(q[1], q[2], c(0.25, 0.25, 0.25, 0.25))
        }
        left <- seqProbVecLambda(q[5], q[7], m, 0, 0)
        right <- seqProbVecLambda(q[6], q[7], m, 0, 0)
        laVec <- c(left[1:(m / 2)], right[(m / 2 + 1):m])
        for (kind in names(nicks)) {
            value <- logLikAll(data$both, pmat, q[3], q[4], laVec, nu[[paste("both", kind)]], m)
            put("loglik", model, kind, full(q), full(value))
        }
    }
}
