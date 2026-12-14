library(igraph)

# Number of hyperedges =========================================================
no_hypedge <- function(hyp_set) {
  return(as.numeric(length(hyp_set)))
  }

# Number of vertices ===========================================================

no_vertex <- function(hyp_set){
  return(as.numeric(length(unique(unlist(hyp_set)))))
}
# Weighted Adjacency Matrix ====================================================
weighted_adj <- function(hyp_set){
  
  m <- as.numeric(length(hyp_set))
  n <- as.numeric(length(unique(unlist(hyp_set))))
  n_max <- max(unique(unlist(hyp_set)))
  
  wt.A <- matrix(0,n_max,n_max)
  for (ii in 1:m) {
    wt.A[hyp_set[[ii]],hyp_set[[ii]]] <- wt.A[hyp_set[[ii]],hyp_set[[ii]]] + 1
  }
  diag(wt.A) <- 0
  
  return(wt.A[sort(unique(unlist(hyp_set))), sort(unique(unlist(hyp_set)))])
}


# Binary Adjacency Matrix ======================================================
binary_adj <- function(hyp_set){
  return(ifelse(weighted_adj(hyp_set) >= 1, 1, 0))
}
# Degree distribution ========================================================== 
total_collaboration <- function(hyp_set){
  wt.A <-  weighted_adj(hyp_set)
  return(rowSums(wt.A))
}

unique_collaborator <- function(hyp_set){
  return(rowSums(binary_adj(hyp_set)))
}

unique_collaboration <- function(hyp_set){
  n <- no_vertex(hyp_set)
  m <- no_hypedge(hyp_set)
  number_hyp_incl <- unlist(lapply(1:n, function(i){
    sum(unlist(lapply(1:m, function(j) i %in% hyp_set[[j]] )))
  }))
  return(number_hyp_incl)
}


# Type 2 two stars =============================================================

type2_twostars <- function(hyp_set, apx_itr){
  # ============================================================================
  get_common_vertices <- function(x, y){
    return(sort(union(x,y)))
  }
  # ============================================================================
  restricted_adjacency_matrix <- function(hyp_set, sub_n){
    wt_A <- matrix(0, nrow = sub_n, ncol = sub_n)
    wt_A[hyp_set, hyp_set] <- 1
    diag(wt_A) <- 0
    return(wt_A)
  }
  # ============================================================================
  twostar_2_func <- function(mat1, mat2){
    denom <- sum(mat1 %*% mat2 - mat1 * mat2, na.rm = T)
    return(c( denom))
  }
  # ============================================================================
  color_twostar_count_2 <- function(hyp_set, m,n, apx_itr){
    twostar_list <- lapply(1:apx_itr, function(apx_itr_i){
      subset_m2 <- sample(1:m, 2, replace = F)
      
      all_vertices <- get_common_vertices(hyp_set[[subset_m2[1]]], hyp_set[[subset_m2[2]]])
      
      sub_n <- length(all_vertices)
      
      wt_A_i  <- restricted_adjacency_matrix(match(hyp_set[[subset_m2[1]]], all_vertices), sub_n)
      wt_A_j  <- restricted_adjacency_matrix(match(hyp_set[[subset_m2[2]]], all_vertices), sub_n)
      
      return(twostar_2_func(wt_A_i, wt_A_j))
    })
    return(sum(unlist(twostar_list)))
  }
  m <- as.numeric(length(hyp_set))
  n <- as.numeric(length(unique(unlist(hyp_set))))
  return(color_twostar_count_2(hyp_set, m,n, apx_itr)/apx_itr)
}

# Type 2 clustering coefficient ================================================
type2_clustering_coefficient <- function(hyp_set, apx_itr){
  
  # ==============================================================================
  get_common_vertices <- function(x, y){
    return(sort(union(x,y)))
  }
  # ==============================================================================
  restricted_adjacency_matrix <- function(hyp_edge, sub_n){
    wt_A <- matrix(0, nrow = sub_n, ncol = sub_n)
    wt_A[hyp_edge, hyp_edge] <- 1
    diag(wt_A) <- 0
    return(wt_A)
  }
  # ==============================================================================
  clus_2_mat_tr <- function(mat1, mat2){
    num <- sum(diag(mat1 %*% mat2 %*% mat2 + mat1 %*% mat1 %*% mat2), na.rm = T) 
    denom <- sum(mat1 %*% mat2 - mat1 * mat2, na.rm = T)
    return(c(num, denom))
  }
  # ==============================================================================
  color_clus_coeff_2 <- function(hyp_set, m,n, apx_itr){
    clus_list <- lapply(1:apx_itr, function(apx_itr_i){
      subset_m2 <- sample(1:m, 2, replace = F)
      
      all_vertices <- get_common_vertices(hyp_set[[subset_m2[1]]], hyp_set[[subset_m2[2]]])
      
      sub_n <- length(all_vertices)
      
      wt_A_i  <- restricted_adjacency_matrix(match(hyp_set[[subset_m2[1]]], all_vertices), sub_n)
      wt_A_j  <- restricted_adjacency_matrix(match(hyp_set[[subset_m2[2]]], all_vertices), sub_n)
      
      return(clus_2_mat_tr(wt_A_i, wt_A_j))
    })
    return( sum(unlist(clus_list)[-2*c(1:apx_itr)])/sum(unlist(clus_list)[2*c(1:apx_itr)]) )
  }
  m <- as.numeric(length(hyp_set))
  n <- as.numeric(length(unique(unlist(hyp_set))))
  return(color_clus_coeff_2(hyp_set, m,n, apx_itr))
}


# Binarized edge density =======================================================
bin_edge_density <- function(hyp_set){
  return(edge_density(graph_from_adjacency_matrix(binary_adj(hyp_set))))
}

# Binarized two stars ==========================================================
bin_twostars_scaled <-  function(hyp_set){
  Adj_mat <-  binary_adj(hyp_set)
  n_v <- nrow(Adj_mat)
  rho <- sum(Adj_mat)/(n_v*(n_v-1))
  deg <- sum(choose(rowSums(Adj_mat), 2))
    
  return((deg/choose(n_v,3))/(rho^2))
}

# Binarized cluserting coeff ===================================================
bin_clustering_coefficient_scaled <- function(hyp_set){
  Adj_mat <-  binary_adj(hyp_set)
  n_v <- nrow(Adj_mat)
  graph_gen <- graph_from_adjacency_matrix(Adj_mat)
  rho <- sum(Adj_mat)/(n_v*(n_v-1))
    # transitivity/sparsity
  return(transitivity(graph_gen)/rho) 
}


# Fast complete Type 2 statistics ==============================================

hypergraph_incidence_complete <- function(hyp_set) {
  hyp_set <- lapply(hyp_set, unique)
  vertices <- unique(unlist(hyp_set, use.names = FALSE))
  sizes <- as.numeric(lengths(hyp_set))
  H <- Matrix::sparseMatrix(
    i = match(unlist(hyp_set, use.names = FALSE), vertices),
    j = rep(seq_along(hyp_set), lengths(hyp_set)),
    x = rep(1, sum(sizes)),
    dims = c(length(vertices), length(hyp_set))
  )
  list(H = H, sizes = sizes)
}

# Pair kernel for hyperedges of sizes a,b and intersection size c:
# D = c*(a-1)*(b-1) - c*(c-1)
# N = c*(c-1)*(a+b-4)
# The exact denominator and numerator are sums over unordered pairs.
# W, when supplied, is the unmodified weighted vertex projection H H^T.
type2_totals_complete <- function(H, sizes, W = NULL, block_size = 512L) {
  m <- ncol(H)
  n <- nrow(H)
  if (m < 2L || n == 0L) return(c(num = 0, denom = 0))
  # T1 = sum over vertices of cross-products of incident edge-size weights.
  w <- sizes - 1
  T1 <- (sum(as.numeric(H %*% w)^2) - sum(sizes * w^2)) / 2

  T2 <- 0
  num <- 0
  # Use the smaller Gram dimension. Work in column blocks to bound
  # temporary memory if the hyperedge projection is used.
  if (m <= n) {
    for (start in seq.int(1L, m, by = block_size)) {
      ids <- seq.int(start, min(m, start + block_size - 1L))
      C <- Matrix::crossprod(H, H[, ids, drop = FALSE])
      s <- summary(methods::as(C, "generalMatrix"))
      keep <- s$i < ids[s$j] & s$x >= 2
      i <- s$i[keep]
      j <- ids[s$j[keep]]
      z <- s$x[keep] * (s$x[keep] - 1)
      T2 <- T2 + sum(z)
      num <- num + sum(z * (sizes[i] + sizes[j] - 4))
    }
  } else {
    # For unordered vertex pairs {u,v}, let W_uv be the number of
    # incident hyperedges containing both vertices and B_uv the sum
    # of (edge size - 2) over those hyperedges.
    # T2 = 2*sum_{u<v} choose(W_uv,2)
    # N  = 2*sum_{u<v} (W_uv-1)*B_uv.
    if (is.null(W)) W <- Matrix::tcrossprod(H)
    B <- Matrix::tcrossprod(H %*% Matrix::Diagonal(x = sizes - 2), H)
    s <- summary(Matrix::triu(W, k = 1L))
    keep <- s$x >= 2
    if (any(keep)) {
      i <- s$i[keep]
      j <- s$j[keep]
      z <- s$x[keep]
      T2 <- sum(z * (z - 1))
      num <- 2 * sum((z - 1) * as.numeric(B[cbind(i, j)]))
    }
  }
  c(num = num, denom = T1 - T2)
}

type2_twostars_complete <- function(hyp_set) {
  inc <- hypergraph_incidence_complete(hyp_set)
  if (ncol(inc$H) < 2L) return(NaN)
  totals <- type2_totals_complete(inc$H, inc$sizes)
  unname(totals['denom'] / choose(ncol(inc$H), 2))
}

type2_clustering_coefficient_complete <- function(hyp_set) {
  inc <- hypergraph_incidence_complete(hyp_set)
  totals <- type2_totals_complete(inc$H, inc$sizes)
  unname(totals['num'] / totals['denom'])
}
