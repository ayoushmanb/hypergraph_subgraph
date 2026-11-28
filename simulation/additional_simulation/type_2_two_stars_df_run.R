source("./support_functions/type_2_two_stars_df-supp.R")

# ==============================================================================

m <- 500 # number of hyp edges
n <- 1000 # number of vertices
MC.rep <- 200 # MC iteration to approximate true variance
apx_itr <-  round(m^1.5) # approximate iteration for incomplete U-stat
exponent <- 5
d_exp_val <- c(0.1, 0.167, 0.25, 0.5, 0.6, 0.75, 0.9)
d_values <- round(c(1, m^(d_exp_val))) # for no filtering

n.prob <- dpois(2:n, 6) # Hyperedge sizes follow Poi(6)
n.prob <- n.prob/sum(n.prob) # probability


type_2_two_stars_values <- pbmclapply(1:MC.rep, function(mc_rep){
  return(get.val1(n,m, n.prob,exponent, apx_itr,d_values))
}, mc.cores = 20, mc.set.seed = F, mc.style = "ETA")

type_2_two_stars_values_mat <- matrix(unlist(type_2_two_stars_values),
                                      byrow = T, nrow = MC.rep)/apx_itr
type_2_two_stars_values_mat <- sqrt(m)*(type_2_two_stars_values_mat- mean(type_2_two_stars_values_mat[,1]))/
  sd(sqrt(m)*type_2_two_stars_values_mat[,1])


file_name <- paste0("type_2_two_stars_df_",m,"_",n,"_exp",exponent)

pdf(paste0(file_name,".pdf"))
plot_density_matrix(type_2_two_stars_values_mat,d_exp_val)
dev.off()

save.image(paste0(file_name,".RData"))