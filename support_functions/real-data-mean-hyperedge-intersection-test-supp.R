# Support functions: mean hyperedge intersection size.
# Uses base R only.

# Load hyperedges; each is a set of distinct recorded vertex IDs.
read_hyperedges <- function(dataset, period = NULL) {
  # NULL preserves the original pooled-data analysis.
  suffix <- if (is.null(period)) "" else paste0("_", period)
  path <- file.path(source_dir,
                    paste0(tolower(dataset), "_test", suffix, ".RData"))
  if (!file.exists(path)) stop("Missing dataset: ", path)
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  stopifnot(is.list(e$hyp_edge_list2))
  h <- lapply(e$hyp_edge_list2, function(x) unique(x[!is.na(x)]))
  if (remove_empty) h <- h[lengths(h) > 0L]
  stopifnot(length(h) > 2L)
  h
}

# Reindex vertices once for efficient degree counting in every subsample.
encode_hyperedges <- function(hyp_set) {
  vertices <- unique(unlist(hyp_set, use.names = FALSE))
  list(edges = lapply(hyp_set, match, table = vertices), n = length(vertices))
}

# Sum_{i<j} |h_i intersect h_j| = Sum_v choose(d_v, 2).
# The denominator includes ALL pairs, even pairs with empty intersection.
mean_intersection_size <- function(edges, n) {
  m <- length(edges)
  stopifnot(m >= 2L)
  ids <- as.integer(unlist(edges, use.names = FALSE))
  d <- as.numeric(tabulate(ids, nbins = n))
  sum(d * (d - 1)) / (as.numeric(m) * (m - 1))
}

subsampling_ci <- function(x, center, m, b, alpha = 0.025) {
  stopifnot(all(is.finite(x)), is.finite(center), b >= 2L, b < m)
  se <- sqrt(b / m * mean((x - center)^2))
  hw <- qnorm(1 - alpha / 2) * se
  c(estimate = center, lower = center - hw, upper = center + hw, se = se)
}

analyze <- function(dataset, period = NULL) {
  h <- read_hyperedges(dataset, period = period)
  m <- length(h)
  b <- round(const * m / log(m))
  stopifnot(b >= 2L, b < m)
  message(dataset, if (!is.null(period)) paste0(" (", period, ")") else "",
          ": m = ", m, ", b = ", b)
  enc <- encode_hyperedges(h)
  full <- mean_intersection_size(enc$edges, enc$n)

  set.seed(seed)
  indices <- replicate(sub.rep, sample.int(m, b, replace = FALSE),
                       simplify = FALSE)
  worker <- function(idx) mean_intersection_size(enc$edges[idx], enc$n)
  vals <- if (.Platform$OS.type != "windows" && n.core > 1L) {
    parallel::mclapply(indices, worker, mc.cores = n.core)
  } else lapply(indices, worker)
  if (!all(vapply(vals, function(x) is.numeric(x) && length(x) == 1L &&
                  is.finite(x), logical(1)))) stop("Subsampling failed: ", dataset)
  x <- unlist(vals, use.names = FALSE)

  center <- mean(x)
  ci <- subsampling_ci(x, center, m, b, alpha)
  ci_full <- subsampling_ci(x, full, m, b, alpha)
  prefix <- if (remove_empty) "mean_hyperedge_intersection_no_empty" else
    "mean_hyperedge_intersection"
  
  list(main = data.frame(dataset = dataset, estimate = unname(ci["estimate"]),
                         lower = max(0, unname(ci["lower"])), upper = unname(ci["upper"])),
       diagnostic = data.frame(dataset = dataset, m = m, b = b,
                               empty_edges = sum(lengths(h) == 0L),
                               full_estimate = full, subsample_mean = center,
                               center_difference = center - full,
                               lower_full = unname(ci_full["lower"]),
                               upper_full = unname(ci_full["upper"]),
                               se = unname(ci["se"])))
}

