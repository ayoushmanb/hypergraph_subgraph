source("./support_functions/real-data-sparse-graphon-clus-coeff-supp.R")

# period_text <- "2021_2024" # "2020_2024" # "2015_2019"
# JASA ===============================================================================
# load the data set
load(paste0("./real_data/data_collection/jasa_test_", period_text, ".RData"))
bin.A.jasa <- binary_adj(hyp_edge_list2)
n.jasa <- nrow(bin.A.jasa)
b.jasa <- ceiling(n.jasa/log(n.jasa))
rho.jasa <- edge_density(graph_from_adjacency_matrix(bin.A.jasa))
jasa.true <- transitivity(graph_from_adjacency_matrix(bin.A.jasa)) 

# subsampling
jasa.cc <- vertex_subsampling(bin.A.jasa, b.jasa, 1000,
                              transitivity_fun_scaled, 1)

# JCGS ==============================================================================
# load the data set
load(paste0("./real_data/data_collection/jcgs_test_", period_text, ".RData"))
bin.A.jcgs <- binary_adj(hyp_edge_list2)
n.jcgs <- nrow(bin.A.jcgs)
b.jcgs <- ceiling(n.jcgs/log(n.jcgs))
rho.jcgs <- edge_density(graph_from_adjacency_matrix(bin.A.jcgs)) 
jcgs.true <- transitivity(graph_from_adjacency_matrix(bin.A.jcgs)) 

# subsampling
jcgs.cc <- vertex_subsampling(bin.A.jcgs, b.jcgs, 1000, transitivity_fun_scaled, 1)

# EMI ===============================================================================
# load the data set
load(paste0("./real_data/data_collection/emi_test_", period_text, ".RData"))
bin.A.emi <- binary_adj(hyp_edge_list2)
n.emi <- nrow(bin.A.emi)
b.emi <- ceiling(n.emi/log(n.emi))
rho.emi <- edge_density(graph_from_adjacency_matrix(bin.A.emi)) 
emi.true <- transitivity(graph_from_adjacency_matrix(bin.A.emi)) 

# subsampling
emi.cc <- vertex_subsampling(bin.A.emi, b.emi, 1000, transitivity_fun_scaled, 1)

# Movie ===============================================================================
# load the data set
load(paste0("./real_data/data_collection/movie_test_", period_text, ".RData"))
bin.A.mov <- binary_adj(hyp_edge_list2)
n.mov <- nrow(bin.A.mov)
b.mov <- ceiling(n.mov/log(n.mov))
rho.mov <- edge_density(graph_from_adjacency_matrix(bin.A.mov)) # 0.001812831
mov.true <- transitivity(graph_from_adjacency_matrix(bin.A.mov)) # 0.2718159

# subsampling
mov.cc <- vertex_subsampling(bin.A.mov, b.mov, 1000, transitivity_fun_scaled, 1)

# Save the data ================================================================
dir.create("./output/real_data_period", showWarnings = FALSE, recursive = T)
save.image(paste0("./output/real_data_period/real-data-graphon_comparison-clus-coeff_5_", period_text, ".RData"))

# Individual 97.5% confidence intervals ========================================

# alpha <- 0.025

output_dir <- "./output/real_data_period/overlap_ci_results"
fig_dir <- "./output/real_data_period/overlap_ci_results"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Subsampling quantile-based confidence interval ===============================

subsampling_ci <- function(x, center, n, b, alpha = 0.025) {
  
  x <- as.numeric(x)
  center <- as.numeric(center)
  n <- as.numeric(n)
  b <- as.numeric(b)
  
  valid <- x[is.finite(x)]
  
  if (length(valid) < 30L)
    stop("Insufficient finite subsampling statistics")
  
  if (!is.finite(center) || !is.finite(n) ||
      !is.finite(b) || n <= b || b < 2)
    stop("Check full statistic and sample/subsample sizes")
  
  z <- sqrt(b) * (valid - center)
  
  q <- quantile(
    z,
    probs = c(alpha / 2, 1 - alpha / 2),
    names = FALSE
  )
  
  ci <- c(
    center - q[2] / sqrt(n),
    center - q[1] / sqrt(n)
  )
  
  names(ci) <- c("lower", "upper")
  
  if (any(!is.finite(ci)))
    stop("Nonfinite CI bounds")
  
  if (length(valid) < length(x))
    warning(length(x) - length(valid),
            " nonfinite subsampling results excluded")
  
  list(
    ci = ci,
    kept = length(valid),
    total = length(x)
  )
}

# Construct individual confidence intervals =====================================

datasets <- c("JCGS", "JASA", "EMI", "Movie")

nvals <- c(n.jcgs, n.jasa, n.emi, n.mov)

bvals <- c(b.jcgs, b.jasa, b.emi, b.mov)

rhos <- c(rho.jcgs, rho.jasa, rho.emi, rho.mov)

raw_transitivity <- c(jcgs.true, jasa.true, emi.true, mov.true)

subsamples <- list(jcgs.cc, jasa.cc, emi.cc, mov.cc)

# Validate full-data statistics ================================================

if (any(!is.finite(rhos) | rhos <= 0))
  stop("Invalid edge density")

if (length(unique(nvals)) == 1L &&
    length(unique(rhos)) == 1L &&
    length(unique(raw_transitivity)) == 1L)
  stop("All four datasets appear to represent the same graph")

# Full-data density-normalized clustering coefficients ==========================

fulls <- raw_transitivity / rhos

# Individual confidence intervals ===============================================

rows <- lapply(seq_along(datasets), function(i) {
  
  res <- subsampling_ci(
    x = subsamples[[i]],
    center = fulls[i],
    n = nvals[i],
    b = bvals[i],
    alpha = alpha
  )
  
  data.frame(
    dataset = datasets[i],
    estimate = fulls[i],
    lower = unname(res$ci[["lower"]]),
    upper = unname(res$ci[["upper"]])
  )
})

ci_table <- do.call(rbind, rows)

print(ci_table, row.names = FALSE, digits = 8)

# Save individual CIs ==========================================================

write.csv(
  ci_table,
  file.path(
    output_dir,
    paste0("binary_clustering_individual_CIs_", period_text, ".csv")
  ),
  row.names = FALSE
)
