library(Matrix)
library(pbmcapply)

# Parameters ===================================================================

# alpha <- 0.025
# n.core <- 10
sub.rep <- 1000
const <- 1.5

set.seed(1234)

# Construct Type 2 two-star kernel matrix =======================================

type2_twostars_kernel <- function(hyp_set){
  
  m <- length(hyp_set)
  
  # Remove duplicated vertices and missing IDs
  hyp_set <- lapply(hyp_set, function(x) unique(x[!is.na(x)]))
  
  # Hyperedge sizes
  hyp_size <- as.numeric(lengths(hyp_set))
  
  # Reindex vertices
  ids <- unlist(hyp_set, use.names = FALSE)
  all_vertices <- unique(ids)
  
  n <- length(all_vertices)
  
  if (n == 0L) {
    return(Matrix::sparseMatrix(
      i = integer(0),
      j = integer(0),
      x = numeric(0),
      dims = c(m, m)
    ))
  }
  
  # Construct sparse incidence matrix
  H <- Matrix::sparseMatrix(
    i = match(ids, all_vertices),
    j = rep(seq_len(m), lengths(hyp_set)),
    x = rep(1, length(ids)),
    dims = c(n, m)
  )
  
  # Hyperedge intersection matrix
  C <- Matrix::crossprod(H)
  
  # Retain strictly upper triangular part
  C <- Matrix::triu(C, k = 1)
  
  # Compressed sparse column format
  C <- methods::as(C, "CsparseMatrix")
  
  # Extract nonzero hyperedge intersection sizes
  i <- C@i + 1L
  j <- rep.int(seq_len(m), diff(C@p))
  c_ij <- C@x
  
  # Type 2 two-star kernel
  kernel_values <- c_ij * (
    (hyp_size[i] - 1) * (hyp_size[j] - 1) -
      (c_ij - 1)
  )
  
  # Construct sparse kernel matrix
  K <- Matrix::sparseMatrix(
    i = i,
    j = j,
    x = kernel_values,
    dims = c(m, m)
  )
  
  # Remove explicit zero entries
  K <- Matrix::drop0(K)
  
  return(K)
}

# Complete U-statistic =========================================================

type2_twostars_complete <- function(K){
  
  m <- nrow(K)
  
  if (m < 2L) return(NA_real_)
  
  return(sum(K) / choose(m, 2))
}

# Subsampling: Complete U-statistic ============================================

get.val2.complete <- function(K, sub.rep, s.m, n.core = 10){
  
  m <- nrow(K)
  
  stopifnot(s.m >= 2L, s.m < m)
  
  denominator <- choose(s.m, 2)
  
  # Generate subsample indices before parallelization
  samp.list <- lapply(seq_len(sub.rep), function(sub_itr){
    
    sort(sample.int(m, s.m, replace = FALSE))
    
  })
  
  # Compute complete U-statistic for each subsample
  worker <- function(samp.hyp){
    
    sub.K <- K[samp.hyp, samp.hyp, drop = FALSE]
    
    return(sum(sub.K) / denominator)
  }
  
  # Parallel computation
  if (.Platform$OS.type != "windows" && n.core > 1L) {
    
    sub.twostar <- pbmclapply(
      samp.list,
      worker,
      mc.cores = min(n.core, sub.rep),
      mc.preschedule = TRUE,
      mc.style = "ETA",
      mc.set.seed = TRUE
    )
    
  } else {
    
    sub.twostar <- lapply(samp.list, worker)
    
  }
  
  # Check that all subsampling iterations succeeded
  valid <- vapply(sub.twostar, function(x){
    is.numeric(x) && length(x) == 1L && is.finite(x)
  }, logical(1))
  
  if (!all(valid)) {
    stop("One or more subsampling iterations failed.")
  }
  
  return(unlist(sub.twostar, use.names = FALSE))
}

# Load the data set ============================================================

hyp_edge_list1 <- local({
  load("./real_data/data_collection/jcgs_test.RData")
  hyp_edge_list2
})

hyp_edge_list2 <- local({
  load("./real_data/data_collection/jasa_test.RData")
  hyp_edge_list2
})

hyp_edge_list3 <- local({
  load("./real_data/data_collection/emi_test.RData")
  hyp_edge_list2
})

hyp_edge_list4 <- local({
  load("./real_data/data_collection/movie_test.RData")
  hyp_edge_list2
})

# Number of hyperedges and vertices ============================================

# JCGS
m1 <- length(hyp_edge_list1)
n1 <- length(unique(unlist(hyp_edge_list1)))

# JASA
m2 <- length(hyp_edge_list2)
n2 <- length(unique(unlist(hyp_edge_list2)))

# EMI
m3 <- length(hyp_edge_list3)
n3 <- length(unique(unlist(hyp_edge_list3)))

# Movie
m4 <- length(hyp_edge_list4)
n4 <- length(unique(unlist(hyp_edge_list4)))

# Subsample sizes ==============================================================

s.m1 <- round(const * m1 / log(m1))
s.m2 <- round(const * m2 / log(m2))
s.m3 <- round(const * m3 / log(m3))
s.m4 <- round(const * m4 / log(m4))

# Construct kernel matrices ====================================================

K1 <- type2_twostars_kernel(hyp_edge_list1)
K2 <- type2_twostars_kernel(hyp_edge_list2)
K3 <- type2_twostars_kernel(hyp_edge_list3)
K4 <- type2_twostars_kernel(hyp_edge_list4)

# Complete U-statistics: Full test datasets ====================================

fulls <- c(
  JCGS = type2_twostars_complete(K1),
  JASA = type2_twostars_complete(K2),
  EMI = type2_twostars_complete(K3),
  Movie = type2_twostars_complete(K4)
)

print(fulls, digits = 10)

# Subsampling ==================================================================

# JCGS

sub.tri.ct.mc1 <- get.val2.complete(
    K1, sub.rep, s.m1, n.core)

# JASA
sub.tri.ct.mc2 <- get.val2.complete(
  K2, sub.rep, s.m2, n.core
)

# EMI
sub.tri.ct.mc3 <- get.val2.complete(
  K3, sub.rep, s.m3, n.core
)

# Movie
sub.tri.ct.mc4 <- get.val2.complete(
  K4, sub.rep, s.m4, n.core
)

# Individual 97.5% confidence intervals ========================================

subsampling_ci <- function(x, center, n, b, alpha = 0.025){
  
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
  
  return(list(
    ci = ci,
    se = se,
    kept = length(valid),
    total = length(x)
  ))
}

# Construct individual confidence intervals =====================================

datasets <- c("JCGS", "JASA", "EMI", "Movie")

mvals <- c(m1, m2, m3, m4)

bvals <- c(s.m1, s.m2, s.m3, s.m4)

# Subsample Type 2 two-star frequencies
# These are already normalized by choose(b, 2)

subsamples <- list(
  sub.tri.ct.mc1,
  sub.tri.ct.mc2,
  sub.tri.ct.mc3,
  sub.tri.ct.mc4
)

# Individual confidence intervals

rows <- lapply(seq_along(datasets), function(i){
  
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

# # Save the data ================================================================
 
output_dir <- "./output/real_data/overlap_ci_results"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Save individual confidence intervals

write.csv(
  ci_table,
  file.path(
    output_dir,
    "type2_twostars_complete_individual_CIs.csv"
  ),
  row.names = FALSE
)

