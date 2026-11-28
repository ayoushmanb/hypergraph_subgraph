# Type-II two-star density: reanalyze EXISTING saved ratio-comparison draws.
# NOTE: original get.val2() returns SUMS over choose(b,2) random pairs.
# Divide by choose(b,2) before forming each individual CI.

period_text <- "2021_2024" # "2020_2024" # "2015_2019"

saved_file <- file.path("large_files/real_data_period", paste0("real-data-twostar-2_5_v3_", period_text, ".RData"))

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

# Match the ORIGINAL Type-II pairwise CI approach: a normal critical value
# qnorm(1-alpha/2) and a root-mean-square deviation of subsample statistics.
# For INDIVIDUAL statistics, use the properly centered deviations T_b - T_full.
# This is an adaptation of the original ratio CI, not the identical ratio formula.
subsampling_ci <- function(x, center, n, b, alpha = 0.05) {
  x <- as.numeric(x)
  valid <- x[is.finite(x)]
  if (length(valid) < 30L) stop("Insufficient finite saved subsample statistics")
  if (!is.finite(center) || !is.finite(n) || !is.finite(b) ||
      n <= b || b < 2) stop("Check full statistic and sample/subsample sizes")

  # The original CI uses the square root of a mean squared deviation,
  # not a quantile interval and not sd(x). Under sqrt(sample size) scaling:
  rms <- sqrt(mean((valid - center)^2))
  se <- sqrt(b / n) * rms
  half_width <- stats::qnorm(1 - alpha / 2) * se
  ci <- c(lower = center - half_width, upper = center + half_width)
  if (any(!is.finite(ci))) stop("Nonfinite CI bounds")
  if (length(valid) < length(x))
    warning(length(x) - length(valid), " nonfinite subsampling results excluded")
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
       main = "Individual 95% Wald CIs (saved subsamples)")
  axis(2, at = 4:1, labels = names, las = 1)
  segments(ci_table$lower, 4:1, ci_table$upper, 4:1, lwd = 2)
  points(ci_table$estimate, 4:1, pch = 19)
  dev.off()
  invisible(list(individual_CIs = ci_table, pairwise_overlap = overlap_table))
}

# Interpretation: non-overlap of two 95% CIs is a conservative screening
# criterion. It is NOT identical to a two-sample test at the 5% level.

keys <- c(paste0("sub.tri.ct.mc", 1:4), paste0("m", 1:4),
          paste0("s.m", 1:4))
e <- restore_saved(saved_file, keys)
datasets <- c("JCGS", "JASA", "EMI", "Movie")

hyp_edge_list1 <- local({load(paste0("./real_data/data_collection/jcgs_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list2 <- local({load(paste0("./real_data/data_collection/jasa_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list3 <- local({load(paste0("./real_data/data_collection/emi_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list4 <- local({load(paste0("./real_data/data_collection/movie_test_", period_text, ".RData")); hyp_edge_list2})

source("./support_functions/summary-stat-supp.R")

# full_estimates <- c(JCGS = type2_twostars(hyp_edge_list1, choose(no_hypedge(hyp_edge_list1),2)),
#                     JASA = type2_twostars(hyp_edge_list2, choose(no_hypedge(hyp_edge_list2),2)),
#                     EMI = type2_twostars(hyp_edge_list3, choose(no_hypedge(hyp_edge_list3),2)),
#                     Movie = type2_twostars(hyp_edge_list4, choose(no_hypedge(hyp_edge_list4),2)))

# 2015-2020
# full_estimates <- c(JCGS = 0.01009613, 
#                     JASA = 0.033310831,
#                     EMI = 1.37038, 
#                     Movie = 0.68800781)

# 2021-2024
# full_estimates <- c(JCGS = 0.004859454,
#                     JASA = 0.05125921,
#                     EMI = 2.71800128,
#                     Movie = 0.33802998)


rows <- lapply(seq_along(datasets), function(i) {
  name <- datasets[i]
  m <- as.numeric(saved_value(e, paste0("m", i)))
  b <- as.numeric(saved_value(e, paste0("s.m", i)))
  raw_counts <- as.numeric(saved_value(e, paste0("sub.tri.ct.mc", i)))
  x <- raw_counts / choose(b, 2)
  center <- full_estimates[[name]]
  center_type <- "verified full-data estimate"
  if (is.na(center)) {
    center <- mean(x[is.finite(x)])
    center_type <- "saved subsample mean (MC proxy)"
    warning(name, ": using saved subsample mean as approximate center. ",
            "Supply its verified full-data density in full_estimates for exact centering.")
  }
  res <- subsampling_ci(x, center = center, n = m, b = b, alpha = alpha)
  data.frame(dataset = name, estimate = center, lower = unname(res$ci[[1L]]),
             upper = unname(res$ci[[2L]]), sample_size = m,
             subsample_size = b, valid_subsamples = res$kept,
             ci_method = "Normal, root-mean-square subsampling SE",
             center_source = center_type, row.names = NULL)
})
ci_table <- do.call(rbind, rows)
results <- make_outputs(ci_table, "type2_twostars", "Type-II two-star density")
