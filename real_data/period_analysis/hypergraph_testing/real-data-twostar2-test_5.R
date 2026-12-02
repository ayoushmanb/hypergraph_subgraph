source('./support_functions/real-data-twostar2-test-supp.R')
source('./support_functions/summary-stat-supp.R')

# Load the data set ============================================================

# period_text <- # "2021_2024" # "2015_2020"

hyp_edge_list1 <- local({load(paste0("./real_data/data_collection/jcgs_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list2 <- local({load(paste0("./real_data/data_collection/jasa_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list3 <- local({load(paste0("./real_data/data_collection/emi_test_", period_text, ".RData")); hyp_edge_list2})
hyp_edge_list4 <- local({load(paste0("./real_data/data_collection/movie_test_", period_text, ".RData")); hyp_edge_list2})

# JCGS
m1 <- length(hyp_edge_list1) # number of hyp edges
n1 <- length(unique(unlist(hyp_edge_list1))) # number of vertices

# JASA
m2 <- length(hyp_edge_list2) # number of hyp edges
n2 <- length(unique(unlist(hyp_edge_list2))) # number of vertices

# EMI
m3 <- length(hyp_edge_list3) # number of hyp edges
n3 <- length(unique(unlist(hyp_edge_list3))) # number of vertices

# Movie
m4 <- length(hyp_edge_list4) # number of hyp edges
n4 <- length(unique(unlist(hyp_edge_list4))) # number of vertices

# Subsampling ==================================================================

const <- 1.5
s.m1 <- round(const*m1/log(m1)) # Subsample sizes
s.m2 <- round(const*m2/log(m2)) # Subsample sizes
s.m3 <- round(const*m3/log(m3)) # Subsample sizes
s.m4 <- round(const*m4/log(m4)) # Subsample sizes
sub.rep <- 1000 # Number of subsamples

# n.core <- 10 # number of cores to use

# =============================================================================

sub.tri.ct.mc1 <- get.val2(n1, m1, hyp_edge_list1, 1000, s.m1, choose(s.m1, 2)) # JCGS

sub.tri.ct.mc2 <- get.val2(n2, m2, hyp_edge_list2, 1000, s.m2, choose(s.m2, 2)) # JASA

sub.tri.ct.mc3 <- get.val2(n3, m3, hyp_edge_list3, 1000, s.m3, choose(s.m3, 2)) # EMI

sub.tri.ct.mc4 <- get.val2(n4, m4, hyp_edge_list4, 1000, s.m4, choose(s.m4, 2)) # Movie

# Save the data ================================================================
dir.create("./output/real_data_period", showWarnings = FALSE, recursive = T)
save.image(paste0("./output/real_data_period/real-data-twostar-2_5_v3_", period_text, ".RData"))

# Individual 97.5% confidence intervals ========================================

# alpha <- 0.025

output_dir <- "./output/real_data_period/overlap_ci_results"
fig_dir <- "./output/real_data_period/overlap_ci_results"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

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

# if (period_text == "2015_2020") {
#   fulls <- c(JCGS = 0.00909613, JASA = 0.036310831, EMI = 1.37038, Movie = 0.68800781)
# } else if (period_text == "2021_2024") {
#   fulls <- c(JCGS = 0.004469454, JASA = 0.05365921, EMI = 2.71800128, Movie = 0.33802998)
# } else {
#   fulls <- c(JCGS = type2_twostars(hyp_edge_list1, choose(no_hypedge(hyp_edge_list1),2)),
#               JASA = type2_twostars(hyp_edge_list2, choose(no_hypedge(hyp_edge_list2),2)),
#               EMI = type2_twostars(hyp_edge_list3, choose(no_hypedge(hyp_edge_list3),2)),
#               Movie = type2_twostars(hyp_edge_list4, choose(no_hypedge(hyp_edge_list4),2)))
#   
# }


# fulls <- c(JCGS = type2_twostars(hyp_edge_list1, choose(no_hypedge(hyp_edge_list1),2)),
#            JASA = type2_twostars(hyp_edge_list2, choose(no_hypedge(hyp_edge_list2),2)),
#            EMI = type2_twostars(hyp_edge_list3, choose(no_hypedge(hyp_edge_list3),2)),
#            Movie = type2_twostars(hyp_edge_list4, choose(no_hypedge(hyp_edge_list4),2)))

fulls <- c(JCGS = mean(sub.tri.ct.mc1 / choose(s.m1, 2)),
           JASA = mean(sub.tri.ct.mc2 / choose(s.m2, 2)),
           EMI = mean(sub.tri.ct.mc3 / choose(s.m3, 2)),
           Movie = mean(sub.tri.ct.mc4 / choose(s.m4, 2)))


# Normalize subsample counts to obtain two-star densities =======================

subsamples <- list(
  sub.tri.ct.mc1 / choose(s.m1, 2),
  sub.tri.ct.mc2 / choose(s.m2, 2),
  sub.tri.ct.mc3 / choose(s.m3, 2),
  sub.tri.ct.mc4 / choose(s.m4, 2)
)


# Individual confidence intervals ===============================================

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
    paste0("type2_twostars_individual_CIs_", period_text, ".csv")
  ),
  row.names = FALSE
)