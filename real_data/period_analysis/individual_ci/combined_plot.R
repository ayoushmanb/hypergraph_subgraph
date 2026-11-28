library(ggplot2)
library(dplyr)
library(readr)

# =============================================================================
# Directories
# =============================================================================

res_dir <- "./large_files/real_data_5/overlap_ci_results"
fig_dir <- "./figures/real_data_5/overlap_ci_results"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# Read individual confidence intervals
# =============================================================================

type2_twostars <- read_csv(
  file.path(res_dir, "type2_twostars_individual_CIs.csv"),
  show_col_types = FALSE
) %>%
  mutate(statistic = "Type 2 Two-Stars")

type2_clustering <- read_csv(
  file.path(res_dir, "type2_clustering_individual_CIs.csv"),
  show_col_types = FALSE
) %>%
  mutate(statistic = "Type 2 Clustering Coefficient")

binary_twostars <- read_csv(
  file.path(res_dir, "binary_twostars_individual_CIs.csv"),
  show_col_types = FALSE
) %>%
  mutate(statistic = "Binary Two-Stars")

binary_clustering <- read_csv(
  file.path(res_dir, "binary_clustering_individual_CIs.csv"),
  show_col_types = FALSE
) %>%
  mutate(statistic = "Binary Clustering Coefficient")

# =============================================================================
# Combine all four statistics
# =============================================================================

ci_all <- bind_rows(
  type2_twostars,
  type2_clustering,
  binary_twostars,
  binary_clustering
)

# Dataset order: top to bottom
ci_all$dataset <- factor(
  ci_all$dataset,
  levels = rev(c("JCGS", "JASA", "EMI", "Movie"))
)

# Facet order
ci_all$statistic <- factor(
  ci_all$statistic,
  levels = c(
    "Type 2 Two-Stars",
    "Type 2 Clustering Coefficient",
    "Binary Two-Stars",
    "Binary Clustering Coefficient"
  )
)

# =============================================================================
# Dataset-specific colors
# =============================================================================

dataset_colors <- c(
  "JCGS"  = "#0072B2",
  "JASA"  = "#D55E00",
  "EMI"   = "#009E73",
  "Movie" = "#CC79A7"
)

# =============================================================================
# Combined confidence interval plot
# =============================================================================

p <- ggplot(
  ci_all,
  aes(
    x = estimate,
    y = dataset,
    color = dataset
  )
) +
  
  # Horizontal confidence intervals
  geom_errorbar(
    aes(xmin = lower, xmax = upper),
    orientation = "y",
    width = 0.15,
    linewidth = 0.85
  ) +
  
  # Point estimates
  geom_point(
    size = 3,
    shape = 16
  ) +
  
  # Four panels
  facet_wrap(
    ~ statistic,
    scales = "free_x",
    ncol = 2
  ) +
  
  # Dataset colors
  scale_color_manual(
    values = dataset_colors
  ) +
  
  # Axis labels
  labs(
    x = "Confidence Interval",
    y = NULL,
    color = "Dataset"
  ) +
  
  # Publication-style theme
  theme_bw(base_size = 20) +
  
  theme(
    strip.background = element_rect(
      fill = "grey95",
      color = "black"
    ),
    
    strip.text = element_text(
      face = "bold"
    ),
    
    axis.text.x = element_text(
      color = "black"
    ),
    
    axis.text.y = element_text(
      color = "black"
    ),
    
    # axis.title.x = element_text(
    # ),
    
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      linewidth = 0.7
    ),
    
    legend.position = "bottom",
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 12
    ),
    
    legend.key.width = grid::unit(1.3, "cm"),
    
    panel.spacing = grid::unit(1.2, "lines"),
    
    plot.margin = margin(12, 15, 12, 12)
  )

# =============================================================================
# Display plot
# =============================================================================

print(p)

# =============================================================================
# Save plots
# =============================================================================

ggsave(
  filename = file.path(fig_dir, "combined_individual_CIs_5.pdf"),
  plot = p,
  width = 11,
  height = 8
)

ggsave(
  filename = file.path(fig_dir, "combined_individual_CIs_5.png"),
  plot = p,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)

# =============================================================================
# Save combined CI table
# =============================================================================

write.csv(
  ci_all,
  file.path(res_dir, "combined_individual_CIs_5.csv"),
  row.names = FALSE
)
