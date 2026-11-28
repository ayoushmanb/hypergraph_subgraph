library(ggplot2)
library(dplyr)
library(readr)

# =============================================================================
# Directories
# =============================================================================

res_dir <- "./large_files/real_data_period/overlap_ci_results"
fig_dir <- "./figures/real_data_period/overlap_ci_results"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# Read individual confidence intervals for both periods
# =============================================================================

periods <- c("2015_2020", "2021_2024")

stat_labels <- c(
  "type2_twostars"    = "Type 2 Two-Stars",
  "type2_clustering"  = "Type 2 Clustering Coefficient",
  "binary_twostars"   = "Binary Two-Stars",
  "binary_clustering" = "Binary Clustering Coefficient"
)

ci_all <- bind_rows(
  lapply(names(stat_labels), function(stat) {
    bind_rows(
      lapply(periods, function(period) {
        read_csv(
          file.path(
            res_dir,
            paste0(stat, "_individual_CIs_", period, ".csv")
          ),
          show_col_types = FALSE
        ) %>%
          mutate(
            statistic = stat_labels[stat],
            period = period
          )
      })
    )
  })
)

# =============================================================================
# Factor ordering
# =============================================================================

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

# Period order
ci_all$period <- factor(
  ci_all$period,
  levels = c("2015_2020", "2021_2024"),
  labels = c("2015-2020", "2021-2024")
)

# Slight vertical separation between periods
ci_all <- ci_all %>%
  mutate(
    y_pos = as.numeric(dataset) +
      ifelse(period == "2015-2020", 0.17, -0.17)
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
    y = y_pos,
    color = dataset
  )
) +
  
  # Horizontal confidence intervals
  geom_errorbar(
    aes(
      xmin = lower,
      xmax = upper,
      linetype = period
    ),
    orientation = "y",
    width = 0.12,
    linewidth = 0.85
  ) +
  
  # Point estimates
  geom_point(
    aes(shape = period),
    size = 3
  ) +
  
  # Four panels
  facet_wrap(
    ~ statistic,
    scales = "free_x",
    ncol = 2
  ) +
  
  # Dataset labels on y-axis
  scale_y_continuous(
    breaks = seq_along(levels(ci_all$dataset)),
    labels = levels(ci_all$dataset)
  ) +
  
  # Dataset colors
  scale_color_manual(
    values = dataset_colors
  ) +
  
  # Period-specific line types
  scale_linetype_manual(
    values = c(
      "2015-2020" = "solid",
      "2021-2024" = "dashed"
    )
  ) +
  
  # Period-specific point shapes
  scale_shape_manual(
    values = c(
      "2015-2020" = 16,
      "2021-2024" = 17
    )
  ) +
  
  # Axis labels
  labs(
    x = "Confidence Interval",
    y = NULL,
    color = "Dataset",
    linetype = "Period",
    shape = "Period"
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
    
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      linewidth = 0.7
    ),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      size = 12,
      face = "bold"
    ),
    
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
  filename = file.path(fig_dir, "combined_individual_CIs_periods_2015_2020_2021_2024.pdf"),
  plot = p,
  width = 11,
  height = 8
)

ggsave(
  filename = file.path(fig_dir, "combined_individual_CIs_periods_2015_2020_2021_2024.png"),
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
  ci_all %>% select(-y_pos),
  file.path(res_dir, "combined_individual_CIs_periods_2015_2020_2021_2024.csv"),
  row.names = FALSE
)
