library(Matrix)
library(pbmcapply)

# Parameters ===================================================================

# Set period_text before sourcing this script, e.g.:
# period_text <- "2015_2020"
# period_text <- "2021_2024"

if (!exists("period_text", inherits = TRUE))
  stop("Set period_text before running this script.")

stopifnot(is.character(period_text), length(period_text) == 1L,
          !is.na(period_text), grepl("^[0-9]{4}_[0-9]{4}$", period_text))

if (!exists("alpha", inherits = TRUE)) alpha <- 0.025
if (!exists("n.core", inherits = TRUE)) n.core <- 10L
sub.rep <- 1000L
const <- 1.5

set.seed(1234)

# Construct Type 2 clustering kernel matrices =======================================

type2_clustering_kernel <- function(hyp_set) {

  m <- length(hyp_set)

  # Remove duplicated vertices and missing IDs; retain empty hyperedges
  hyp_set <- lapply(hyp_set, function(x) unique(x[!is.na(x)]))
  hyp_size <- as.numeric(lengths(hyp_set))

  # Reindex vertices
  ids <- unlist(hyp_set, use.names = FALSE)
  all_vertices <- unique(ids)
  n <- length(all_vertices)

  if (n == 0L) {
    K <- Matrix::sparseMatrix(
      i = integer(0), j = integer(0), x = numeric(0),
      dims = c(m, m)
    )
    return(list(numerator = K, denominator = K))
  }

  # Sparse incidence matrix
  H <- Matrix::sparseMatrix(
    i = match(ids, all_vertices),
    j = rep(seq_len(m), lengths(hyp_set)),
    x = rep(1, length(ids)),
    dims = c(n, m)
  )

  # Hyperedge intersections: strictly upper triangular part
  C <- Matrix::triu(Matrix::crossprod(H), k = 1)
  C <- methods::as(C, "CsparseMatrix")

  # Extract nonzero intersection sizes
  i <- C@i + 1L
  j <- rep.int(seq_len(m), diff(C@p))
  c_ij <- C@x

  # Type 2 two-star kernel
  denominator_values <- c_ij * (
    (hyp_size[i] - 1) * (hyp_size[j] - 1) -
      (c_ij - 1)
  )

  K_denom <- Matrix::drop0(Matrix::sparseMatrix(
    i = i, j = j, x = denominator_values,
    dims = c(m, m)
  ))

  # Type 2 triangle kernel
  numerator_values <- c_ij * (c_ij - 1) *
    (hyp_size[i] + hyp_size[j] - 4)

  K_num <- Matrix::drop0(Matrix::sparseMatrix(
    i = i, j = j, x = numerator_values,
    dims = c(m, m)
  ))

  return(list(numerator = K_num, denominator = K_denom))
}

# Complete Type 2 clustering coefficient ========================================

type2_clustering_complete <- function(K) {

  if (nrow(K$denominator) < 2L) return(NA_real_)

  numerator <- sum(K$numerator)
  denominator <- sum(K$denominator)

  if (denominator <= 0) return(NA_real_)

  return(numerator / denominator)
}

# Subsampling: Complete U-statistics ===========================================

get.val2.complete <- function(K, sub.rep, s.m, n.core = 10) {

  m <- nrow(K$denominator)

  stopifnot(s.m >= 2L, s.m < m, sub.rep >= 1L, n.core >= 1L)

  # Generate subsample indices before parallelization
  samp.list <- lapply(seq_len(sub.rep), function(sub_itr) {
    sort(sample.int(m, s.m, replace = FALSE))
  })

  # Compute the exact statistic for each subsample
  worker <- function(samp.hyp) {
    numerator <- sum(K$numerator[samp.hyp, samp.hyp, drop = FALSE])
    denominator <- sum(K$denominator[samp.hyp, samp.hyp, drop = FALSE])

    if (denominator <= 0) return(NA_real_)

    return(numerator / denominator)
  }

  # Multicore subsampling with progress bar (serial on Windows)
  cores <- if (.Platform$OS.type == "windows") 1L else
    min(n.core, sub.rep)

  if (cores > 1L) {
    sub.out <- pbmcapply::pbmclapply(
      samp.list,
      worker,
      mc.cores = cores,
      mc.preschedule = TRUE,
      mc.style = "ETA",
      mc.set.seed = TRUE
    )
  } else {
    sub.out <- lapply(samp.list, worker)
  }

  # Check all workers succeeded
  valid <- vapply(sub.out, function(x) {
    is.numeric(x) && length(x) == 1L && (is.na(x) || is.finite(x))
  }, logical(1))

  if (!all(valid)) stop("One or more subsampling iterations failed.")

  return(unlist(sub.out, use.names = FALSE))
}

# Load the data set ============================================================

hyp_edge_list1 <- local({load(paste0("./real_data/data_collection/jcgs_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list2 <- local({load(paste0("./real_data/data_collection/jasa_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list3 <- local({load(paste0("./real_data/data_collection/emi_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list4 <- local({load(paste0("./real_data/data_collection/movie_test_", period_text, ".RData")); hyp_edge_list2})

m1 <- length(hyp_edge_list1) # number of hyp edges
n1 <- length(unique(unlist(hyp_edge_list1))) # number of vertices

m2 <- length(hyp_edge_list2) # number of hyp edges
n2 <- length(unique(unlist(hyp_edge_list2))) # number of vertices

m3 <- length(hyp_edge_list3) # number of hyp edges
n3 <- length(unique(unlist(hyp_edge_list3))) # number of vertices

m4 <- length(hyp_edge_list4) # number of hyp edges
n4 <- length(unique(unlist(hyp_edge_list4))) # number of vertices

# Subsample sizes ==============================================================

s.m1 <- round(const * m1 / log(m1))
s.m2 <- round(const * m2 / log(m2))
s.m3 <- round(const * m3 / log(m3))
s.m4 <- round(const * m4 / log(m4))

# Construct kernel matrices ====================================================

K1 <- type2_clustering_kernel(hyp_edge_list1)
K2 <- type2_clustering_kernel(hyp_edge_list2)
K3 <- type2_clustering_kernel(hyp_edge_list3)
K4 <- type2_clustering_kernel(hyp_edge_list4)

# Complete U-statistics: Full test datasets ====================================

fulls <- c(
  JCGS = type2_clustering_complete(K1),
  JASA = type2_clustering_complete(K2),
  EMI = type2_clustering_complete(K3),
  Movie = type2_clustering_complete(K4)
)

print(fulls, digits = 10)

# Subsampling ==================================================================

# JCGS
sub.tri.ct.mc1 <- get.val2.complete(K1, sub.rep, s.m1, n.core)

# JASA
sub.tri.ct.mc2 <- get.val2.complete(K2, sub.rep, s.m2, n.core)

# EMI
sub.tri.ct.mc3 <- get.val2.complete(K3, sub.rep, s.m3, n.core)

# Movie
sub.tri.ct.mc4 <- get.val2.complete(K4, sub.rep, s.m4, n.core)

# Subsampling normal-based confidence interval ================================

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
  
  rms <- sqrt(mean((valid - center)^2))
  
  se <- sqrt(b / n) * rms
  
  half_width <- qnorm(1 - alpha / 2) * se
  
  ci <- c(
    center - half_width,
    center + half_width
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

mvals <- c(m1, m2, m3, m4)
bvals <- c(s.m1, s.m2, s.m3, s.m4)

# Subsample Type 2 clustering coefficients
# Ratios of exact kernel sums; retain zero values.
subsamples <- list(
  sub.tri.ct.mc1,
  sub.tri.ct.mc2,
  sub.tri.ct.mc3,
  sub.tri.ct.mc4
)

# Individual 97.5% confidence intervals (centered at full-data estimates)

rows <- lapply(seq_along(datasets), function(i) {

  res <- subsampling_ci(
    x = subsamples[[i]],
    center = fulls[i],
    n = mvals[i],
    b = bvals[i],
    alpha = alpha
  )

  data.frame(
    dataset = datasets[i],
    estimate = unname(fulls[i]),
    lower = max(0, unname(res$ci[["lower"]])),
    upper = unname(res$ci[["upper"]])
  )
})

ci_table <- do.call(rbind, rows)

print(ci_table, row.names = FALSE, digits = 8)

# Save the data ================================================================

output_dir <- "./output/real_data_period/overlap_ci_results"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  ci_table,
  file.path(
    output_dir,
    paste0("type2_clustering_complete_individual_CIs_", period_text, ".csv")
  ),
  row.names = FALSE
)

# Save subsampling results without saving the entire workspace
save(
  fulls, mvals, bvals, subsamples, ci_table,
  period_text, alpha, sub.rep, const,
  file = file.path(
    "./output/real_data_period",
    paste0("real-data-test-clus-coeff-2_5_complete_", period_text, ".RData")
  )
)
