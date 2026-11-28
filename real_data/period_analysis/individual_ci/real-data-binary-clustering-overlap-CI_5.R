# Binary-projection scaled clustering coefficient: reuse saved draws.
# Individual full statistic is transitivity / edge density (rho).

period_text <- "2015_2020"  # "2021_2024" # "2020_2024" # "2015_2019"

saved_file <- file.path("large_files/real_data_period", paste0("real-data-graphon_comparison-clus-coeff_5_", period_text, ".RData"))
# This script REUSES saved subsampling output. It does NOT resample,
# run get.val2(), run vertex_subsampling(), or use parallel workers.
# Run from the hypergraph_subgraph project root (which contains large_files/).

alpha <- 0.025
output_dir <- file.path("large_files/real_data_period", "overlap_ci_results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fig_dir <- file.path("figures/real_data_period", "overlap_ci_results")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

restore_saved <- function(path, needed) {
  e <- new.env(parent = .GlobalEnv)
  if (file.exists(path)) {
    load(path, envir = e)  # never overwrite current workspace objects
    message("Reused stored results in: ", normalizePath(path))
  } else if (all(vapply(needed, exists, logical(1),
                        envir = .GlobalEnv, inherits = FALSE))) {
    message("RData file not found; using objects already in the workspace.")
    return(.GlobalEnv)
  } else {
    stop("Saved results missing. Set saved_file to the correct .RData path: ", path)
  }
  missing <- needed[!vapply(needed, exists, logical(1),
                             envir = e, inherits = FALSE)]
  if (length(missing))
    stop("The saved RData file does not contain: ", paste(missing, collapse = ", "))
  e
}

saved_value <- function(e, name) {
  if (!exists(name, envir = e, inherits = FALSE))
    stop("Required saved object not found: ", name)
  get(name, envir = e, inherits = FALSE)
}

# EXACT FORM of the original subsampling_CI.numeric() quantile method:
# invert empirical quantiles of sqrt(b) * (T_b - T_full).
subsampling_ci <- function(x, center, n, b, alpha = 0.05) {
  x <- as.numeric(x)
  valid <- x[is.finite(x)]
  if (length(valid) < 30L) stop("Insufficient finite saved subsample statistics")
  if (!is.finite(center) || !is.finite(n) || !is.finite(b) ||
      n <= b || b < 2) stop("Check full statistic and sample/subsample sizes")
  # Remove nonfinite raw draws above; scaled draws must also be finite.
  z <- sqrt(b) * (valid - center)
  if (any(!is.finite(z))) {
    stop("Nonfinite scaled subsampling values; inspect the stored statistics")
  }
  q <- as.numeric(stats::quantile(z,
                                  probs = c(alpha / 2, 1 - alpha / 2),
                                  names = FALSE, na.rm = TRUE))
  if (length(q) != 2L || any(!is.finite(q))) {
    stop("Could not compute finite subsampling quantiles")
  }
  # Set names only AFTER computing the numerical interval bounds.
  ci <- c(center - q[[2L]] / sqrt(n), center - q[[1L]] / sqrt(n))
  names(ci) <- c("lower", "upper")
  if (any(!is.finite(ci))) {
    stop("Nonfinite CI bounds. Check full-data estimate and stored draws")
  }
  if (length(valid) < length(x)) {
    warning(length(x) - length(valid), " nonfinite subsampling results excluded")
  }
  list(ci = ci, kept = length(valid), total = length(x))
}

make_outputs <- function(ci_table, prefix, xlab) {
  if (!all(is.finite(as.matrix(ci_table[c("estimate", "lower", "upper")])))) {
    stop("The CI table has nonfinite estimates or bounds; check subsampling_ci()")
  }
  names <- ci_table$dataset
  pair_id <- combn(seq_along(names), 2L)
  overlap_table <- do.call(rbind, lapply(seq_len(ncol(pair_id)), function(j) {
    i <- pair_id[1L, j]; k <- pair_id[2L, j]
    overlap_length <- max(0, min(ci_table$upper[i], ci_table$upper[k]) -
                             max(ci_table$lower[i], ci_table$lower[k]))
    overlaps <- ci_table$lower[i] <= ci_table$upper[k] &&
                ci_table$lower[k] <= ci_table$upper[i]
    data.frame(dataset_1 = names[i], dataset_2 = names[k],
               intervals_overlap = overlaps,
               nonoverlap = !overlaps,
               overlap_length = overlap_length)
  }))
  write.csv(ci_table, file.path(output_dir, paste0(prefix, "_individual_CIs_", period_text, ".csv")),
            row.names = FALSE)
  write.csv(overlap_table,
            file.path(output_dir, paste0(prefix, "_pairwise_overlap_", period_text, ".csv")),
            row.names = FALSE)
  print(ci_table, row.names = FALSE, digits = 8)
  print(overlap_table, row.names = FALSE, digits = 8)

  pdf(file.path(fig_dir, paste0(prefix, "_individual_CIs_", period_text, ".pdf")),
      width = 8.5, height = 5)
  limits <- range(c(ci_table$lower, ci_table$upper))
  if (diff(limits) == 0) limits <- limits + c(-1, 1) *
    max(1e-5, abs(limits[1L]) * 0.02)
  plot(NA_real_, NA_real_, xlim = limits, ylim = c(0.5, 4.5),
       yaxt = "n", xlab = xlab, ylab = "",
       main = "Individual 95% subsampling-quantile CIs")
  axis(2, at = 4:1, labels = names, las = 1)
  segments(ci_table$lower, 4:1, ci_table$upper, 4:1, lwd = 2)
  points(ci_table$estimate, 4:1, pch = 19)
  dev.off()
  invisible(list(individual_CIs = ci_table, pairwise_overlap = overlap_table))
}

# Interpretation: non-overlap of two 95% CIs is a conservative screening
# criterion. It is NOT identical to a two-sample test at the 5% level.

# Important validation: the originally uploaded binary scripts repeatedly
# used binary_adj(hyp_edge_list2) for JCGS, JASA, EMI and Movie. If the cached
# run really did that, the saved results cannot compare four distinct graphs.
# Detect that particularly likely failure mode and stop rather than give a
# misleading set of CI comparisons.
check_distinct_graphs <- function(n, rho, full) {
  same <- function(v) all(is.finite(v)) &&
    all(abs(v - v[1L]) < 1e-12 * max(1, abs(v[1L])))
  if (same(n) && same(rho) && same(full)) {
    stop("Saved results appear to be from the SAME graph in all four cases. ",
         "The original binary script used hyp_edge_list2 for each dataset; ",
         "please check/correct that run. These draws cannot establish ",
         "four-dataset confidence-interval comparisons.")
  }
}

short_names <- c("jcgs", "jasa", "emi", "mov")
datasets <- c("JCGS", "JASA", "EMI", "Movie")
keys <- unlist(lapply(short_names, function(s)
  c(paste0("n.", s), paste0("b.", s), paste0("rho.", s),
    paste0(s, ".true"), paste0(s, ".cc"))))
e <- restore_saved(saved_file, keys)

nvals <- vapply(short_names, function(s) as.numeric(saved_value(e, paste0("n.", s))), numeric(1))
rhos <- vapply(short_names, function(s) as.numeric(saved_value(e, paste0("rho.", s))), numeric(1))
raw_transitivity <- vapply(short_names, function(s) as.numeric(saved_value(e, paste0(s, ".true"))), numeric(1))
if (any(!is.finite(rhos) | rhos <= 0)) stop("Invalid stored edge density")
check_distinct_graphs(nvals, rhos, raw_transitivity)
fulls <- raw_transitivity / rhos

rows <- lapply(seq_along(datasets), function(i) {
  short <- short_names[i]; name <- datasets[i]
  n <- nvals[i]
  b <- as.numeric(saved_value(e, paste0("b.", short)))
  x <- as.numeric(saved_value(e, paste0(short, ".cc")))
  center <- fulls[i]
  res <- subsampling_ci(x, center = center, n = n, b = b, alpha = alpha)
  data.frame(dataset = name, estimate = center, lower = unname(res$ci[[1L]]),
             upper = unname(res$ci[[2L]]), sample_size = n,
             subsample_size = b, valid_subsamples = res$kept,
             ci_method = "Original subsampling quantiles",
             row.names = NULL)
})
ci_table <- do.call(rbind, rows)
results <- make_outputs(ci_table, "binary_clustering", "Binary scaled clustering coefficient")
