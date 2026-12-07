# Pairwise Wald confidence intervals for Table S2 under independence.
# Compare networks WITHIN each period and the same network BETWEEN periods.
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

# Choose the temporal partition. The contrast is always
# estimate(period_1) - estimate(period_2).
# The default matches the uploaded driver; uncomment the second line to use
# the alternative partition. Run once for each partition if both are needed.
S2.periods <- c("2015_2019", "2020_2024")
# S2.periods <- c("2015_2020", "2021_2024")
stopifnot(length(S2.periods) == 2L, !anyDuplicated(S2.periods),
          all(grepl("^[0-9]{4}_[0-9]{4}$", S2.periods)))
S2.starts <- as.integer(substr(S2.periods, 1L, 4L))
S2.ends <- as.integer(substr(S2.periods, 6L, 9L))
stopifnot(all(S2.starts <= S2.ends), S2.ends[1L] < S2.starts[2L])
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

# Between-period comparisons within the SAME network ============================
# H0: theta(period_1) = theta(period_2), against H1: theta(period_1) != theta(period_2).
# Reuse the full estimates and marginal SEs already computed above. No new
# subsampling, no FPC and no clipping of confidence intervals for differences.
# Assumption: independence between period-specific estimates.

S2.get_marginals <- function(tab, period) {
  # Each marginal estimate occurs in several within-period pairwise rows.
  # Recover it once, using the dataset and statistic as keys, not row order.
  a <- data.frame(statistic = tab$statistic, dataset = tab$dataset_1,
                  estimate = tab$estimate_1, se = tab$se_1,
                  stringsAsFactors = FALSE)
  b <- data.frame(statistic = tab$statistic, dataset = tab$dataset_2,
                  estimate = tab$estimate_2, se = tab$se_2,
                  stringsAsFactors = FALSE)
  out <- unique(rbind(a, b))
  stopifnot(nrow(out) == length(S2.datasets) * nrow(S2.specs),
            !anyDuplicated(out[c("statistic", "dataset")]),
            all(is.finite(out$estimate)), all(is.finite(out$se)),
            all(out$se >= 0))
  out$period <- period
  out
}

S2.a <- S2.get_marginals(S2.results[[S2.periods[1L]]], S2.periods[1L])
S2.b <- S2.get_marginals(S2.results[[S2.periods[2L]]], S2.periods[2L])
S2.keys <- expand.grid(dataset = S2.datasets, statistic = S2.specs$statistic,
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
S2.key <- function(x) paste(x$statistic, x$dataset, sep = "::")
S2.a <- S2.a[match(S2.key(S2.keys), S2.key(S2.a)), , drop = FALSE]
S2.b <- S2.b[match(S2.key(S2.keys), S2.key(S2.b)), , drop = FALSE]
stopifnot(identical(S2.key(S2.a), S2.key(S2.keys)),
          identical(S2.key(S2.b), S2.key(S2.keys)))

S2.between_period_ci <- function(a, b, alpha = 0.05) {
  stopifnot(identical(S2.key(a), S2.key(b)),
            length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1)
  delta <- a$estimate - b$estimate
  variance <- a$se^2 + b$se^2
  se <- sqrt(variance)
  if (any(!is.finite(se) | se <= 0))
    stop("Nonpositive or nonfinite between-period SE")
  z <- qnorm(1 - alpha / 2)
  lower <- delta - z * se
  upper <- delta + z * se
  data.frame(
    dataset = a$dataset,
    statistic = a$statistic,
    period_1 = a$period,
    period_2 = b$period,
    estimate_1 = a$estimate,
    estimate_2 = b$estimate,
    difference = delta,
    se_1 = a$se,
    se_2 = b$se,
    variance_indep = variance,
    se_indep = se,
    lower = lower,
    upper = upper,
    p_value = 2 * pnorm(-abs(delta) / se),
    reject = lower > 0 | upper < 0,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

between.period.results <- S2.between_period_ci(S2.a, S2.b, alpha = alpha.pair)
stopifnot(nrow(between.period.results) == 16L,
          !anyDuplicated(between.period.results[c("dataset", "statistic")]))

# Include both period labels in the filename to preserve results from each
# partition if the driver is run again with the other partition.
S2.between.file <- file.path(S2.output_dir, paste0(
  "table_S2_between_period_indep_CIs_",
  paste(S2.periods, collapse = "_vs_"), ".csv"))
write.csv(between.period.results, S2.between.file, row.names = FALSE)

cat("\nBetween-period comparisons: ", gsub("_", "-", S2.periods[1L]),
    " minus ", gsub("_", "-", S2.periods[2L]), "\n", sep = "")
print(between.period.results, row.names = FALSE, digits = 8)

between.period.ci.table <- data.frame(Dataset = S2.datasets, check.names = FALSE)
for (stat in S2.specs$statistic) {
  tab <- between.period.results[between.period.results$statistic == stat, , drop = FALSE]
  tab <- tab[match(S2.datasets, tab$dataset), , drop = FALSE]
  between.period.ci.table[[stat]] <- format_ci(tab)
}
print(between.period.ci.table, row.names = FALSE)
cat("* Rejects equality at the pointwise 5% level.\n")
cat("Between-period results saved to: ", S2.between.file, "\n", sep = "")
