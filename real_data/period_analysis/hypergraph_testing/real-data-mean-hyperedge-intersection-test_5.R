# Mean hyperedge intersection size: period-specific analysis.
# Run from the root of the hypergraph_subgraph repository.
# Uses base R only. Empty hyperedges are retained by default.

source("./support_functions/real-data-mean-hyperedge-intersection-test-supp.R")

# Period and settings ==========================================================

# period_text <- "2015_2020" # or "2021_2024"
if (!exists("period_text", inherits = FALSE)) period_text <- "2015_2020"
stopifnot(is.character(period_text), length(period_text) == 1L,
          !is.na(period_text), nzchar(period_text))

if (!exists("alpha", inherits = FALSE)) alpha <- 0.025
sub.rep <- 1000L
const <- 1.5
if (!exists("n.core", inherits = FALSE)) n.core <- 10L
seed <- 1234L
remove_empty <- FALSE

datasets <- c("JCGS", "JASA", "EMI", "Movie")
source_dir <- "./real_data/data_collection"
output_dir <- "./output/real_data_period/overlap_ci_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Subsampling and individual confidence intervals ==============================

# Loads <dataset>_test_<period_text>.RData from source_dir.
# Centers each interval at the mean of the subsampling statistics,
# as in the pooled mean hyperedge intersection analysis.
res <- lapply(datasets, analyze, period = period_text)
ci_table <- do.call(rbind, lapply(res, `[[`, "main"))
diagnostics <- do.call(rbind, lapply(res, `[[`, "diagnostic"))

message("Period: ", period_text)
print(ci_table, row.names = FALSE, digits = 8)
# print(diagnostics, row.names = FALSE, digits = 8)

# Save individual CIs ==========================================================

prefix <- if (remove_empty) "mean_hyperedge_intersection_no_empty" else
  "mean_hyperedge_intersection"

write.csv(ci_table,
          file.path(output_dir, paste0(prefix, "_individual_CIs_", period_text, ".csv")),
          row.names = FALSE)

# Optional centering diagnostics (exact full-data estimate vs subsample mean).
# write.csv(diagnostics,
#           file.path(output_dir, paste0(prefix, "_centering_check_", period_text, ".csv")),
#           row.names = FALSE)

# Save the data ================================================================

dir.create("./output/real_data_period", showWarnings = FALSE, recursive = TRUE)
workspace_prefix <- if (remove_empty) "real_data_mean_hyperedge_intersection_no_empty" else
  "real_data_mean_hyperedge_intersection"
save.image(file.path("./output/real_data_period",
                     paste0(workspace_prefix, "_", period_text, ".RData")))

# Optional pairwise CI overlap (descriptive, not a direct equality test).
# if (nrow(ci_table) >= 2L) {
#   pairs <- combn(seq_len(nrow(ci_table)), 2L, simplify = FALSE)
#   overlap_table <- do.call(rbind, lapply(pairs, function(p) {
#     a <- ci_table[p[1], ]; b <- ci_table[p[2], ]
#     lo <- max(a$lower, b$lower); hi <- min(a$upper, b$upper)
#     data.frame(dataset1 = a$dataset, dataset2 = b$dataset,
#                overlap = lo <= hi, signed_gap = lo - hi)
#   }))
#   print(overlap_table, row.names = FALSE, digits = 8)
#   write.csv(overlap_table,
#             file.path(output_dir, paste0(prefix, "_pairwise_overlap_", period_text, ".csv")),
#             row.names = FALSE)
# }
