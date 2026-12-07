# Pairwise Wald confidence intervals for Table S2 under independence.
# Compare networks WITHIN each period; no between-period comparisons.
# Run from the root of the existing hypergraph_subgraph repository.
# The four existing period-analysis scripts do not need to be modified.

library(igraph)
library(rje)
library(ggplot2)
library(pbmcapply)
library(RSpectra)
library(tidyr)
library(Matrix)
library(parallel)

alpha <- 0.05      # Preserve the original Table S2 individual CI level
alpha.pair <- 0.05 # Pointwise pairwise Wald CIs
n.core <- 10

S2.periods <- c("2015_2019", "2020_2024")
S2.specs <- data.frame(
  statistic = c("Type 2 two-stars", "Type 2 clustering",
                "Binarized two-stars", "Binarized clustering"),
  script = c(
    "./real_data/period_analysis/hypergraph_testing/real-data-twostar2-test_5_complete.R",
    "./real_data/period_analysis/hypergraph_testing/real-data-type2-clustering-test_5_complete.R",
    "./real_data/period_analysis/sparse_graphon_testing/real-data-sparse-graphon-two-stars_5.R",
    "./real_data/period_analysis/sparse_graphon_testing/real-data-sparse-graphon-clus-coeff_5.R"
  ),
  size.variable = c("mvals", "mvals", "nvals", "nvals"),
  stringsAsFactors = FALSE
)

# Marginal standard error from the existing subsampling replicates ==============

marginal_se <- function(x, center, n, b) {
  x <- as.numeric(x)
  valid <- x[is.finite(x)]

  if (length(valid) < 30L)
    stop("Insufficient finite subsampling statistics")
  if (!is.finite(center) || !is.finite(n) || !is.finite(b) ||
      n <= b || b < 2)
    stop("Check full statistic and sample/subsample sizes")
  if (length(valid) < length(x))
    warning(length(x) - length(valid),
            " nonfinite subsampling results excluded")

  # Match the full-statistic-centered RMS convention of the Type 2 scripts.
  # No finite-population correction; sqrt(b/n) rescales the subsampling SE.
  sqrt(b / n) * sqrt(mean((valid - center)^2))
}

# Pairwise Wald CIs under independence =================================

pairwise_independent_ci <- function(datasets, fulls, subsamples,
                                    nvals, bvals, alpha = 0.05) {
  k <- length(datasets)
  stopifnot(k >= 2L, !anyDuplicated(datasets),
            length(fulls) == k, length(subsamples) == k,
            length(nvals) == k, length(bvals) == k,
            length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1)

  ses <- vapply(seq_len(k), function(i) {
    marginal_se(subsamples[[i]], fulls[i], nvals[i], bvals[i])
  }, numeric(1))

  z <- qnorm(1 - alpha / 2)
  pairs <- combn(seq_len(k), 2L)

  rows <- lapply(seq_len(ncol(pairs)), function(j) {
    i1 <- pairs[1L, j]
    i2 <- pairs[2L, j]

    delta <- unname(fulls[i1] - fulls[i2])
    # Under independence the covariance is zero.
    variance.indep <- ses[i1]^2 + ses[i2]^2
    se.indep <- sqrt(variance.indep)
    if (!is.finite(se.indep) || se.indep <= 0)
      stop("Nonpositive or nonfinite pairwise SE under independence")

    lower <- delta - z * se.indep
    upper <- delta + z * se.indep
    p <- 2 * pnorm(-abs(delta) / se.indep)

    data.frame(
      dataset_1 = datasets[i1],
      dataset_2 = datasets[i2],
      estimate_1 = unname(fulls[i1]),
      estimate_2 = unname(fulls[i2]),
      difference = delta,
      se_1 = ses[i1],
      se_2 = ses[i2],
      variance_indep = variance.indep,
      se_indep = se.indep,
      lower = lower,
      upper = upper,
      p_value = p,
      reject = lower > 0 || upper < 0,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

# Run the Table 4 analysis separately for each period ===========================

S2.datasets <- c("JCGS", "JASA", "EMI", "Movie")
S2.results <- vector("list", length(S2.periods))
names(S2.results) <- S2.periods

for (S2.j in seq_along(S2.periods)) {
  period_text <- S2.periods[S2.j]
  S2.period.results <- vector("list", nrow(S2.specs))

  for (S2.i in seq_len(nrow(S2.specs))) {
    cat("\n", S2.specs$statistic[S2.i], " / ", period_text, "\n", sep = "")
    set.seed(1234)
    source(S2.specs$script[S2.i], local = .GlobalEnv)

    # Capture the current results before the next source overwrites them.
    stopifnot(identical(as.character(datasets), S2.datasets))
    S2.tab <- pairwise_independent_ci(
      datasets, fulls, subsamples,
      get(S2.specs$size.variable[S2.i], envir = .GlobalEnv, inherits = FALSE),
      bvals, alpha = alpha.pair
    )
    stopifnot(nrow(S2.tab) == 6L)
    S2.period.results[[S2.i]] <- data.frame(
      period = period_text,
      statistic = S2.specs$statistic[S2.i],
      S2.tab, stringsAsFactors = FALSE
    )
    print(S2.tab, row.names = FALSE, digits = 8)
  }

  S2.results[[S2.j]] <- do.call(rbind, S2.period.results)
  stopifnot(nrow(S2.results[[S2.j]]) == 24L)
}

# Save the combined results (24 comparisons per period) =========================

pairwise.results <- do.call(rbind, S2.results)
rownames(pairwise.results) <- NULL
stopifnot(nrow(pairwise.results) == 48L,
          !anyDuplicated(pairwise.results[c("period", "statistic", "dataset_1", "dataset_2")]))

S2.output_dir <- "./output/real_data_period/overlap_ci_results_indep"
dir.create(S2.output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(pairwise.results,
          file.path(S2.output_dir, "table_S2_pairwise_indep_CIs.csv"),
          row.names = FALSE)

# Display a compact Table 4-style summary for each period =======================

format_ci <- function(x) {
  sprintf("[%.6g, %.6g]%s", x$lower, x$upper,
          ifelse(x$reject, " *", ""))
}

pairwise.ci.tables <- lapply(S2.results, function(tab) {
  first <- tab[tab$statistic == S2.specs$statistic[1L], , drop = FALSE]
  keys <- paste(first$dataset_1, first$dataset_2, sep = " - ")
  out <- data.frame(Comparison = keys, check.names = FALSE)
  for (stat in S2.specs$statistic) {
    z <- tab[tab$statistic == stat, , drop = FALSE]
    z <- z[match(keys, paste(z$dataset_1, z$dataset_2, sep = " - ")), , drop = FALSE]
    out[[stat]] <- format_ci(z)
  }
  out
})

for (period in S2.periods) {
  cat("\nTable S2: ", gsub("_", "-", period), "\n", sep = "")
  print(pairwise.ci.tables[[period]], row.names = FALSE)
}
cat("* Rejects equality at the pointwise 5% level.\n")
cat("Results saved to: ", file.path(S2.output_dir,
    "table_S2_pairwise_indep_CIs.csv"), "\n", sep = "")
