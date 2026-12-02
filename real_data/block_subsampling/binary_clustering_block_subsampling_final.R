# Binarized scaled clustering coefficient: synchronized consecutive temporal block subsampling
# Run from the repository root. Saves two CSVs and a full RData workspace.
# Reference: Politis and Romano (1994), general subsampling.
# The binary projection statistic is not a hyperedge U-statistic; the
# same block scaling is used only as an exploratory sensitivity assessment.
# Exploratory sensitivity analysis; no claim of finite-sample test validity.

suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(igraph))

# Settings ====================================================================
source_dir <- "./real_data/data_collection"
summary_dir <- "./real_data/data_summary"
seed.split <- 1234L
train_fraction <- 0.1
expected_years <- 2015:2024
alpha.ind <- 0.025  # individual 97.5% CIs (as in manuscript)
alpha.pair <- 0.05  # direct, pointwise pairwise 95% CIs (no multiplicity adjustment)
g.year <- c(3L, 4L, 5L, 7L)
g.quarter <- c(4L, 8L, 12L, 16L)
main.g.year <- 4L
main.g.quarter <- 8L
stopifnot(main.g.year %in% g.year, main.g.quarter %in% g.quarter)

keys <- c("jcgs", "jasa", "emi", "movie")
labels <- c(jcgs="JCGS", jasa="JASA", emi="EMI", movie="Movie")
summary_paths <- setNames(file.path(summary_dir, c(
  "paper_summary_jcgs.csv", "paper_summary_jasa.csv",
  "paper_summary_emi.csv", "movie_summary.csv")), keys)

# Load and verify the actual saved 90% test sets ================================
load_env <- function(path){
  if(!file.exists(path)) stop("Missing file: ", path)
  e <- new.env(parent=emptyenv())
  load(path, envir=e)
  e
}
get_edges <- function(e, name, path){
  if(!exists(name, envir=e, inherits=FALSE)) stop("Missing ",name," in ",path)
  h <- get(name, envir=e, inherits=FALSE)
  if(!is.list(h)) stop(name," is not a list in ",path)
  h
}

get_data <- function(key){
  full_path <- file.path(source_dir,paste0(key,"_all.RData"))
  test_path <- file.path(source_dir,paste0(key,"_test.RData"))
  if(!file.exists(test_path) && key %in% c("jcgs","jasa"))
    test_path <- file.path(source_dir,paste0(key,"_all_test.RData"))
  e_full <- load_env(full_path)
  e_test <- load_env(test_path)
  hyp_edge_list <- get_edges(e_full,"hyp_edge_list",full_path)
  hyp_edge_list2 <- get_edges(e_test,"hyp_edge_list2",test_path)
  m <- length(hyp_edge_list)
  m1 <- round(m*train_fraction)
  m2 <- m-m1
  stopifnot(m1>=1L,m2>=2L)
  set.seed(seed.split)
  sam1 <- sort(sample(seq_len(m),m1,replace=FALSE))
  sam2 <- setdiff(seq_len(m),sam1)
  # Strict check: no arbitrary reordering, reindexing, or guessed split.
  if(length(hyp_edge_list2)!=m2 || !identical(hyp_edge_list[sam2],hyp_edge_list2))
    stop(key,": saved test list does not match reconstructed split. Check R RNG settings and source data.")

  p <- summary_paths[[key]]
  if(!file.exists(p)) stop("Missing summary: ",p)
  s <- read.csv(p,stringsAsFactors=FALSE)
  count <- if(key=="movie") "n_movie" else "n_paper"
  if(!all(c("year",count) %in% names(s))) stop("Invalid columns in ",p)
  n <- s[[count]]
  if(!is.numeric(n) || any(!is.finite(n)) || any(n<0 | n!=floor(n)))
    stop(key,": invalid metadata counts")
  if(sum(n)!=m) stop(key,": summary counts ",sum(n)," do not match full list ",m)
  if(!is.numeric(s$year) || any(!is.finite(s$year)) ||
     !setequal(unique(s$year),expected_years)) stop(key,": invalid or incomplete years")
  # Critical: retain the ORIGINAL row order from data curation.
  # New Movie dataset was scraped in ascending order (2015:2024).
  if(key=="movie" && !identical(as.integer(s$year),as.integer(expected_years)))
    stop("Movie: expected new ascending 2015:2024 summary order")
  year_all <- rep(as.integer(s$year),n)
  year_test <- year_all[sam2]
  if(length(year_test)!=m2 || !setequal(unique(year_test),expected_years))
    stop(key,": incomplete test year metadata")
  # If year labels were saved with the RData files, cross-check them too.
  if(exists("year_all",e_full,inherits=FALSE) &&
     !identical(as.integer(get("year_all",e_full)),year_all))
    stop(key,": saved full years disagree with summary")
  if(exists("year_test",e_test,inherits=FALSE) &&
     !identical(as.integer(get("year_test",e_test)),year_test))
    stop(key,": saved test years disagree with reconstructed years")

  quarter_test <- NULL
  if(key %in% c("jasa","jcgs")){
    if(!"issue" %in% names(s) || !is.numeric(s$issue) ||
       any(!is.finite(s$issue)) || any(s$issue!=floor(s$issue)))
      stop(key,": valid issue metadata required for quarterly analysis")
    if(key=="jasa"){
      # JASA continuous issue numbering starts at 509 in 2015.
      q <- (s$issue-509L) %% 4L+1L
      if(!all(s$year==2015L+(s$issue-509L)%/%4L))
        stop("JASA: issue numbers disagree with years")
    } else {
      q <- s$issue
      if(!all(q %in% 1:4)) stop("JCGS: expected within-year issues 1--4")
    }
    quarter_test <- paste0(year_test,"_Q",rep(q,n)[sam2])
  }
  list(edges=hyp_edge_list2,year=as.character(year_test),quarter=quarter_test,
       train_index=sam1,test_index=sam2,m_full=m,m_train=m1,m_test=m2)
}

# Exact binary graph projection ===============================================
# Vertices are the union of the hyperedges in the selected window, including
# vertices in singleton hyperedges. Edges are the union of the induced cliques.
projection_incidence <- function(hyp_set){
  h <- lapply(hyp_set,function(z) unique(z[!is.na(z)]))
  ids <- unlist(h,use.names=FALSE); vertices <- unique(ids)
  Matrix::sparseMatrix(i=match(ids,vertices),
    j=rep(seq_along(h),lengths(h)),x=rep(1,length(ids)),
    dims=c(length(vertices),length(h)))
}

binary_projection <- function(H){
  if(ncol(H)<2L) return(NULL)
  # Remove only vertices absent from the selected hyperedges, not isolates.
  active <- Matrix::rowSums(H)>0
  H <- H[active,,drop=FALSE]
  n <- nrow(H)
  if(n<3L) return(NULL)
  A <- tcrossprod(H)
  diag(A) <- 0
  A <- Matrix::drop0(A)
  # Co-occurrence >= 1, not weighted co-occurrence.
  A@x[] <- 1
  deg <- as.numeric(Matrix::rowSums(A))
  rho <- sum(deg)/(as.double(n)*(n-1))
  if(!is.finite(rho) || rho<=0) return(NULL)
  list(A=A,n=n,degree=deg,rho=rho)
}

# Same normalization as bin_clustering_coefficient_scaled in summary-stat-supp.R:
# global transitivity (3*triangles / unordered two-stars) / rho.
binary_clustering_stat <- function(H){
  P <- binary_projection(H)
  if(is.null(P) || sum(choose(P$degree,2))<=0) return(NA_real_)
  graph <- igraph::graph_from_adjacency_matrix(P$A,mode="undirected",
                                               weighted=NULL,diag=FALSE)
  igraph::transitivity(graph,type="global",isolates="NaN")/P$rho
}

# Reconstruct the projected graph for each temporal window. The binary
# statistics are not pairwise hyperedge U-statistics.
block_summary <- function(H,period,levels){
  m <- ncol(H); G <- length(levels)
  stopifnot(m>=2L,length(period)==m)
  z <- match(period,levels); stopifnot(!anyNA(z))
  list(H=H,z=z,n=tabulate(z,nbins=G),m=m,U=binary_clustering_stat(H))
}
block_stat <- function(s,I){
  idx <- which(s$z %in% I)
  if(length(idx)<2L) return(NA_real_)
  binary_clustering_stat(s$H[,idx,drop=FALSE])
}

make_subsets <- function(G,g){
  stopifnot(g>=2L,g<G,g==floor(g))
  lapply(seq_len(G-g+1L),function(r) seq.int(r,r+g-1L))
}

# Individual CIs and pairwise comparisons =====================================
individual_ci <- function(V,fulls,G,g,B,block_type){
  se <- sqrt(pmax(0,diag(V)))
  z <- qnorm(1-alpha.ind/2)
  data.frame(dataset=names(fulls),block=block_type,G=G,g=g,B=B,
    estimate=unname(fulls),se=unname(se),confidence=1-alpha.ind,
    lower=ifelse(se>0,pmax(0,unname(fulls-z*se)),NA_real_),
    upper=ifelse(se>0,unname(fulls+z*se),NA_real_),
    row.names=NULL)
}
pairwise_ci <- function(V,fulls,Dfull,G,g,B,block_type){
  zcrit <- qnorm(1-alpha.pair/2)
  pairs <- combn(names(fulls),2,simplify=FALSE)
  rows <- lapply(pairs,function(p){
    a <- p[1]; b <- p[2]; d <- unname(fulls[a]-fulls[b])
    # Direct variance of the contrast, retaining cross-network covariance.
    vd <- (g/G)*mean((Dfull[,a]-Dfull[,b])^2)
    stopifnot(isTRUE(all.equal(vd,unname(V[a,a]+V[b,b]-2*V[a,b]),tolerance=1e-9)))
    se <- sqrt(vd)
    # A zero estimated SE is not sufficient for calibrated inference.
    data.frame(network1=a,network2=b,block=block_type,G=G,g=g,B=B,
      difference=d,se_difference=se,confidence=1-alpha.pair,
      lower=if(se>0) d-zcrit*se else NA_real_,
      upper=if(se>0) d+zcrit*se else NA_real_,row.names=NULL)
  })
  do.call(rbind,rows)
}

# Synchronized consecutive subsampling =========================================
run_subsampling <- function(st,levels,g,block_type){
  G <- length(levels)
  fulls <- vapply(st,function(s) s$U,numeric(1))
  subs <- make_subsets(G,g)
  X <- t(vapply(subs,function(I) vapply(st,block_stat,numeric(1),I=I),fulls))
  colnames(X) <- names(fulls)
  if(any(!is.finite(fulls))) stop("Undefined full-test statistic: ",paste(names(fulls)[!is.finite(fulls)],collapse=", "))
  if(any(!is.finite(X))){
    bad <- which(!is.finite(X),arr.ind=TRUE)
    msg <- apply(bad,1,function(k) paste0(names(fulls)[k[2]]," (",levels[min(subs[[k[1]]])]," to ",levels[max(subs[[k[1]]])],")"))
    stop("Undefined window statistic; no unsynchronized deletion: ",paste(msg,collapse="; "))
  }
  B <- nrow(X); stopifnot(B==G-g+1L)
  Dfull <- sweep(X,2L,fulls,FUN="-")
  # Center at exact full-test statistic, never the subsampling mean.
  # V = g/(G B) sum_r (U*_r-U)(U*_r-U)^T. No random-subset FPC.
  # Same exploratory block-rate scaling as in the Type 2 analysis;
  # not an established convergence rate for scaled projection statistics.
  V <- (g/G)*crossprod(Dfull)/B
  window_labels <- vapply(subs,function(I) paste(levels[min(I)],levels[max(I)],sep=" to "),character(1))
  rownames(X) <- window_labels
  sizes <- t(vapply(subs,function(I) vapply(st,function(s) sum(s$n[I]),numeric(1)),fulls))
  colnames(sizes) <- names(fulls); rownames(sizes) <- window_labels
  list(V=list(consecutive_full=V),fulls=fulls,subsamples=X,
       window_sizes=sizes,window_labels=window_labels,
       individual=individual_ci(V,fulls,G,g,B,block_type),
       results=pairwise_ci(V,fulls,Dfull,G,g,B,block_type),
       subsample_bias=colMeans(X)-fulls)
}

# Execute: require all four datasets; no guessed metadata or skipped networks ===
data <- setNames(lapply(keys,get_data),unname(labels[keys]))
Hlist <- lapply(data,function(d) projection_incidence(d$edges))
full_table <- data.frame(dataset=names(data),
  m_full=vapply(data,function(d) d$m_full,integer(1)),
  m_train=vapply(data,function(d) as.integer(d$m_train),integer(1)),
  m_test=vapply(data,function(d) as.integer(d$m_test),integer(1)),
  estimate=vapply(Hlist,binary_clustering_stat,numeric(1)),row.names=NULL)

if(any(!is.finite(full_table$estimate)))
  stop("Undefined full-test statistic: ",paste(full_table$dataset[!is.finite(full_table$estimate)],collapse=", "))

# Yearly: same 10 years across the four networks.
ylevels <- as.character(expected_years)
year_st <- Map(function(H,d) block_summary(H,d$year,ylevels),Hlist,data)
year_counts <- do.call(cbind,lapply(year_st,function(s) s$n))
rownames(year_counts) <- ylevels
year_results <- setNames(lapply(g.year,function(g) run_subsampling(year_st,ylevels,g,"year")),g.year)

# Quarterly: only JASA and JCGS share issue-level dates.
qnames <- c("JASA","JCGS")
qlevels <- paste0(rep(expected_years,each=4),"_Q",rep(1:4,times=length(expected_years)))
quarter_st <- Map(function(H,d) block_summary(H,d$quarter,qlevels),Hlist[qnames],data[qnames])
quarter_counts <- do.call(cbind,lapply(quarter_st,function(s) s$n))
rownames(quarter_counts) <- qlevels
quarter_results <- setNames(lapply(g.quarter,function(g) run_subsampling(quarter_st,qlevels,g,"quarter")),g.quarter)

all_runs <- c(year_results,quarter_results)
all_results <- do.call(rbind,lapply(all_runs,`[[`,"results")); rownames(all_results) <- NULL
all_individual_CIs <- do.call(rbind,lapply(all_runs,`[[`,"individual")); rownames(all_individual_CIs) <- NULL
main_results <- subset(all_results,(block=="year" & g==main.g.year) | (block=="quarter" & g==main.g.quarter))
main_individual_CIs <- subset(all_individual_CIs,(block=="year" & g==main.g.year) | (block=="quarter" & g==main.g.quarter))
# Console output: all CIs and covariance matrices only ==========================
# Each pairwise interval is pointwise, not simultaneous over the six pairs.
# Two individual 97.5% CIs provide at least 95% joint coverage by Bonferroni
# if their marginal coverage is valid. A direct contrast CI instead uses 95%.
# With only 10 years or 40 quarters, these normal-based intervals are exploratory.
# Overlapping windows are not independent; large g/G can affect calibration.

all_pairwise_CIs <- all_results
main_pairwise_CIs <- main_results

cat("\nIndividual 97.5% confidence intervals (all windows):\n")
print(all_individual_CIs,row.names=FALSE,digits=8)

cat("\nDirect pairwise 95% confidence intervals (all windows):\n")
print(all_pairwise_CIs,row.names=FALSE,digits=8)

# Covariance matrices for every configuration, also retained as R objects.
year_covariances <- lapply(year_results,function(r) r$V$consecutive_full)
quarter_covariances <- lapply(quarter_results,function(r) r$V$consecutive_full)
for(g in names(year_covariances)){
  cat("\nYearly covariance matrix (g = ",g,"):\n",sep="")
  print(year_covariances[[g]],digits=8)
}
for(g in names(quarter_covariances)){
  cat("\nQuarterly covariance matrix (g = ",g,"):\n",sep="")
  print(quarter_covariances[[g]],digits=8)
}

# Save Results =================================================================

output_dir <- "./output/real_data/block_subsampling/binary_clustering"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  all_individual_CIs,
  file = file.path(output_dir, "binary_clustering_individual_CIs.csv"),
  row.names = FALSE
)

write.csv(
  all_pairwise_CIs,
  file = file.path(output_dir, "binary_clustering_pairwise_CIs.csv"),
  row.names = FALSE
)

save.image(
  file = file.path(output_dir, "binary_clustering_block_subsampling.RData")
)


