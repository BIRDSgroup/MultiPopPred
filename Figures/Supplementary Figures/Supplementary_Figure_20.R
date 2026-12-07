
library(dplyr)
library(ggplot2)
library(cowplot)

# ==============================================================================
# 1. LOAD AND CLEAN SOURCE DATA
# ==============================================================================
source_file <- "<PATH TO Source Data 13>"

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
  "bias", "bias_sd"
)

# Forward-fill columns exported from merged spreadsheet cells
fill_down <- function(x) {
  idx <- which(!is.na(x))
  x[idx[findInterval(seq_along(x), idx)]]
}

source_df <- raw_df %>%
  mutate(
    panel   = fill_down(panel),
    trait   = fill_down(trait),
    bias    = fill_down(bias),
    bias_sd = fill_down(bias_sd)
  )

# ==============================================================================
# 2. PLOTTING FUNCTION
# ==============================================================================
a4_theme_fix <- theme_bw(base_size = 9) +
  theme(
    plot.title       = element_text(hjust = 0.5),
    panel.border     = element_blank(),
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    panel.grid.major = element_line(color = "grey92"),
    panel.grid.minor = element_blank(),
    plot.margin      = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
  )

get_individual_plot <- function(df, trait_id, trait_name) {
  cal_summary <- df %>%
    filter(trait == trait_id) %>%
    mutate(
      error_min = mean_obs - 1.96 * se_obs,
      error_max = mean_obs + 1.96 * se_obs
    )
  
  bias       <- cal_summary$bias[1]
  bias_sd    <- cal_summary$bias_sd[1]
  bias_label <- paste0("Bias: ", round(bias, 3), " \u00B1 ", round(bias_sd, 3))
  
  # Symmetric axis limits with 5% padding so error bars are never clipped
  all_values <- c(cal_summary$mean_pred, cal_summary$error_min, cal_summary$error_max)
  global_min <- min(all_values, na.rm = TRUE)
  global_max <- max(all_values, na.rm = TRUE)
  buffer     <- (global_max - global_min) * 0.05
  limit_min  <- global_min - buffer
  limit_max  <- global_max + buffer
  
  ggplot(cal_summary, aes(x = mean_pred, y = mean_obs)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", alpha = 0.6) +
    geom_smooth(
      method = "lm", formula = y ~ x,
      color = "blue", fill = "blue", alpha = 0.2,
      se = TRUE, fullrange = TRUE
    ) +
    geom_errorbar(
      aes(ymin = error_min, ymax = error_max),
      width = (limit_max - limit_min) * 0.02,
      alpha = 0.6
    ) +
    geom_point(size = 3) +
    annotate(
      "text", x = limit_min, y = limit_max,
      label = bias_label, hjust = 0, vjust = 1, size = 5
    ) +
    coord_cartesian(
      xlim = c(limit_min, limit_max),
      ylim = c(limit_min, limit_max)
    ) +
    labs(
      title = trait_name,
      x     = "Mean Predicted Value (Covariate Adjusted)",
      y     = "Mean Observed Value\n(Covariate Adjusted)"
    ) +
    a4_theme_fix
}

# ==============================================================================
# 3. ASSEMBLE 4x2 PANEL (A4)
# ==============================================================================
traits <- c(
  Height = "Height",
  BMI    = "Body Mass Index",
  SBP    = "Systolic Blood Pressure",
  DBP    = "Diastolic Blood Pressure",
  HDL    = "High Density Lipoprotein",
  LDL    = "Low Density Lipoprotein",
  TC     = "Total Cholesterol",
  TG     = "Triglycerides"
)

plots <- lapply(names(traits), function(tr) {
  get_individual_plot(source_df, tr, traits[[tr]])
})

final_figure <- plot_grid(
  plotlist   = plots,
  ncol       = 2,
  align      = "hv",
  axis       = "tblr",
  labels     = paste0(letters[1:8], ")"),
  label_size = 10
)

# ggsave(
#   "/Figures/Plots/Supplementary_Figure_20.pdf", final_figure,
#   width = 8.27, height = 11.69, units = "in"
# )