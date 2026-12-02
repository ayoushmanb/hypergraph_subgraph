# Mean hyperedge intersection size: Table 4.
# Run from the root of the hypergraph_subgraph repository.
# Uses base R only. Empty hyperedges are retained by default.

source("./support_functions/real-data-mean-hyperedge-intersection-test-supp.R")

if (!exists("alpha", inherits = FALSE)) alpha <- 0.025
sub.rep <- 1000L
const <- 1.5
if (!exists("n.core", inherits = FALSE)) n.core <- 10L
seed <- 1234L
remove_empty <- FALSE
datasets <- c("JCGS", "JASA", "EMI", "Movie")
source_dir <- "./real_data/data_collection"
output_dir <- "./output/real_data/overlap_ci_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

res <- lapply(datasets, analyze)
ci_table <- do.call(rbind, lapply(res, `[[`, "main"))
# diagnostics <- do.call(rbind, lapply(res, `[[`, "diagnostic"))
print(ci_table, row.names = FALSE, digits = 8)
# print(diagnostics, row.names = FALSE, digits = 8)
prefix <- if (remove_empty) "mean_hyperedge_intersection_no_empty" else
  "mean_hyperedge_intersection"
write.csv(ci_table, file.path(output_dir, paste0(prefix, "_individual_CIs.csv")),
          row.names = FALSE)

save.image(paste0("./output/real_data/real_data_mean_hyperedge_intersection.RData"))
# write.csv(diagnostics, file.path(output_dir, paste0(prefix, "_centering_check.csv")),
#           row.names = FALSE)
# 
# # Pairwise CI overlap (descriptive criterion, not a direct equality test).
# if (nrow(ci_table) >= 2L) {
#   pairs <- combn(seq_len(nrow(ci_table)), 2L, simplify = FALSE)
#   overlap_table <- do.call(rbind, lapply(pairs, function(p) {
#     a <- ci_table[p[1], ]; b <- ci_table[p[2], ]
#     lo <- max(a$lower, b$lower); hi <- min(a$upper, b$upper)
#     data.frame(dataset1 = a$dataset, dataset2 = b$dataset,
#                overlap = lo <= hi, signed_gap = lo - hi)
#   }))
#   print(overlap_table, row.names = FALSE, digits = 8)
#   write.csv(overlap_table, file.path(output_dir, paste0(prefix, "_pairwise_overlap.csv")),
#             row.names = FALSE)
# }
