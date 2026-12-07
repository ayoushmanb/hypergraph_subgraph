# Pairwise Wald confidence intervals for Table 4 under independence.
# Run from the root of the existing hypergraph_subgraph repository.
# This driver sources the original four analysis scripts without modifying them.

library(igraph)
library(rje)
library(ggplot2)
library(pbmcapply)
library(RSpectra)
library(tidyr)
library(Matrix)
library(parallel)

dir.create("./output", showWarnings = FALSE)

alpha <- 0.025       # Preserve original individual 97.5% CIs
alpha.pair <- 0.05  # Pairwise 95% Wald CIs (pointwise)
n.core <- 10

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

# Column 1: Type 2 two-stars ====================================================

set.seed(1234)
source("./real_data/individual_ci/hypergraph_testing/real-data-twostar2-test-complete.R")

pairwise.type2.twostars <- pairwise_independent_ci(
  datasets, fulls, subsamples, mvals, bvals, alpha = alpha.pair
)
print(pairwise.type2.twostars, row.names = FALSE, digits = 8)

# Column 2: Type 2 clustering coefficient =======================================

set.seed(1234)
source("./real_data/individual_ci/hypergraph_testing/real-data-type2-clustering-test-complete.R")

pairwise.type2.clustering <- pairwise_independent_ci(
  datasets, fulls, subsamples, mvals, bvals, alpha = alpha.pair
)
print(pairwise.type2.clustering, row.names = FALSE, digits = 8)

# Column 3: Binarized two-stars =================================================

set.seed(1234)
source("./real_data/individual_ci/sparse_graphon_testing/real-data-sparse-graphon-two-stars.R")

pairwise.binary.twostars <- pairwise_independent_ci(
  datasets, fulls, subsamples, nvals, bvals, alpha = alpha.pair
)
print(pairwise.binary.twostars, row.names = FALSE, digits = 8)

# Column 4: Binarized clustering coefficient ===================================

set.seed(1234)
source("./real_data/individual_ci/sparse_graphon_testing/real-data-sparse-graphon-clus-coeff.R")

pairwise.binary.clustering <- pairwise_independent_ci(
  datasets, fulls, subsamples, nvals, bvals, alpha = alpha.pair
)
print(pairwise.binary.clustering, row.names = FALSE, digits = 8)

# Combine all four statistics and save the pairwise results =====================

pairwise.results <- rbind(
  data.frame(statistic = "Type 2 two-stars", pairwise.type2.twostars),
  data.frame(statistic = "Type 2 clustering", pairwise.type2.clustering),
  data.frame(statistic = "Binarized two-stars", pairwise.binary.twostars),
  data.frame(statistic = "Binarized clustering", pairwise.binary.clustering)
)
rownames(pairwise.results) <- NULL

output_dir <- "./output/real_data/overlap_ci_results_indep"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  pairwise.results,
  file.path(output_dir, "table_4_pairwise_indep_CIs.csv"),
  row.names = FALSE
)

# Display a compact Table 4-style summary (unrounded values remain in CSV).
format_ci <- function(x) {
  sprintf("[%.6g, %.6g]%s", x$lower, x$upper,
          ifelse(x$reject, " *", ""))
}

pairwise.ci.table <- data.frame(
  Comparison = paste(pairwise.type2.twostars$dataset_1,
                     pairwise.type2.twostars$dataset_2, sep = " - "),
  `Type 2 two-stars` = format_ci(pairwise.type2.twostars),
  `Type 2 clustering` = format_ci(pairwise.type2.clustering),
  `Binarized two-stars` = format_ci(pairwise.binary.twostars),
  `Binarized clustering` = format_ci(pairwise.binary.clustering),
  check.names = FALSE
)
print(pairwise.ci.table, row.names = FALSE)
cat("* Rejects equality at the pointwise 5% level.\n")
