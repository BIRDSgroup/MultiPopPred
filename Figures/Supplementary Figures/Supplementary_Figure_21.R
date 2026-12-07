
library(dplyr)
library(ggplot2)
library(cowplot)

# ==============================================================================
# 1. LOAD AND CLEAN SOURCE DATA
# ==============================================================================
source_file <- "<PATH TO Source Data 14>"

raw_df <- read.csv(
  source_file,
  skip = 1,
  na.strings = c("", "NA"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

colnames(raw_df) <- c(
  "panel", "trait", "decile",
  "mean_pred", "mean_obs", "se_obs",
  "eo_ratio", "eo_ratio_sd"
)

# Forward-fill columns exported from merged spreadsheet cells
fill_down <- function(x) {
  idx <- which(!is.na(x))
  x[idx[findInterval(seq_along(x), idx)]]
}

source_df <- raw_df %>%
  mutate(
    panel       = fill_down(panel),
    trait       = fill_down(trait),
    eo_ratio    = fill_down(eo_ratio),
    eo_ratio_sd = fill_down(eo_ratio_sd)
  )

# ==============================================================================
# 2. PLOTTING FUNCTION 
# ==============================================================================
get_individual_plot <- function(df, trait_id, trait_name) {
  cal_summary <- df %>%
    filter(trait == trait_id)
  
  eo_ratio    <- cal_summary$eo_ratio[1]
  eo_ratio_sd <- cal_summary$eo_ratio_sd[1]
  eo_label    <- paste0("E/O: ", round(eo_ratio, 3), " \u00B1 ", round(eo_ratio_sd, 3))
  
  ggplot(cal_summary, aes(x = mean_pred, y = mean_obs)) +
    # Individual decile points with error bars
    geom_errorbar(
      aes(ymin = mean_obs - 1.96 * se_obs, ymax = mean_obs + 1.96 * se_obs),
      width = 0.01, alpha = 0.5
    ) +
    geom_point(size = 3) +
    
    # Regression line: fullrange = TRUE extends it to the plot edges
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      color = "blue",
      fill = "lightblue",
      alpha = 0.3,
      se = TRUE,
      fullrange = TRUE
    ) +
    
    # E/O ratio annotation
    annotate(
      "text", x = 0.05, y = 0.92,
      label = eo_label,
      hjust = 0, size = 5
    ) +
    
    # Perfect calibration reference line
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
    
    # Force full 0 to 1 range
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    
    labs(
      title = trait_name,
      x     = "Mean Predicted Probability",
      y     = "Observed Proportion of Cases"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14)
    )
}

# ==============================================================================
# 3. ASSEMBLE 4x2 PANEL (A4)
# ==============================================================================
traits <- c(
  "RT"      = "Risk Taking",
  "EDQ"     = "Educational Qualification",
  "ALG"     = "Allergy",
  "Any CVD" = "Any CVD",
  "AST"     = "Asthma",
  "DLP"     = "Dyslipidemia",
  "MP"      = "Morning Person",
  "T2D"     = "Type 2 Diabetes"
)

plots <- lapply(names(traits), function(tr) {
  get_individual_plot(source_df, tr, traits[[tr]])
})

final_figure <- plot_grid(
  plotlist = plots,
  ncol     = 2,
  align    = "hv",
  labels   = c("a)", "b)", "c)", "d)", "e)", "f)", "g)", "h)"),
  scale    = 0.95
)

# ggsave(
#   "/Figures/Plots/Supplementary_Figure_21.pdf", final_figure,
#   width  = 8.27,  # Exact A4 width
#   height = 11.69, # Exact A4 height
#   units  = "in"
# )