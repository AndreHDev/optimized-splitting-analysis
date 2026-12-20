# ==============================================================
# Builds the singular publication figures that compare data-splitting
# strategies (random, stratified, OPDIS, twinning, DPS, SBSS, ...).
# For different task types see "use_case".
# ==============================================================

library(here)
library(tidyr)
library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)

source(here::here("Utils", "my_utils.R"))
source(here::here("Datasets", "datasets.R"))

# Use-case configurations
configs <- list(
  synthetic = list(
    datasets = c(
      "4way_synthetic_dataset1", "4way_cv_synthetic_dataset1",
      "4way_synthetic_dataset2", "4way_cv_synthetic_dataset2",
      "4way_synthetic_dataset3", "4way_cv_synthetic_dataset3"
    ),
    y_limits = list(
      c(0.0, 1.0),  c(0.0, 1.0),
      c(0.1, 0.55), c(0.1, 0.55),
      c(0.2, 0.4),  c(0.2, 0.4)
    ),
      ytext = "Misclassification Rate",
      lower_is_better = TRUE
  ),
  
  real = list(
    datasets = c(
      "4way_phaeno_125_dataset", "4way_cv_phaeno_125_dataset",
      "4way_cancer_dataset",     "4way_cv_cancer_dataset",
      "4way_liver_dataset",      "4way_cv_liver_dataset"
    ),
    y_limits = list(
      c(0.2, 1),   c(0.2, 1),
      c(0.8, 1),   c(0.8, 1),
      c(0.35, 0.8), c(0.35, 0.8)
    ),
    ytext = "Balanced Accuracy",
    lower_is_better = FALSE
  ),
  
  real_reg = list(
    datasets = c(
      "4way_diabetes_dataset", "4way_cv_diabetes_dataset",
      "4way_bodyfat_dataset", "4way_cv_bodyfat_dataset"
    ),
    y_limits = list(
      c(35, 75),   c(35, 75),
      c(0, 10),   c(0, 10)
    ),
    ytext = "Root Mean Squared Error",
    lower_is_better = TRUE
  )
)

# --------------------------------------------------------------
# What panel to generate
# Must be one of names(configs): "synthetic", "real", "real_reg".
# --------------------------------------------------------------
use_case <- "real"


# Readable panel labels
dataset_display_names <- c(
  synthetic_dataset1 = "100 Datapoints",
  synthetic_dataset2 = "1000 Datapoints",
  synthetic_dataset3 = "5000 Datapoints",
  phaeno_125_dataset = "QST Pain",
  cancer_dataset     = "WBCD",
  liver_dataset      = "ILPD",
  diabetes_dataset   = "Diabetes",
  bodyfat_dataset    = "BodyFat"
)

run_label <- function(run_name) {
  scheme <- if (grepl("^4way_cv_", run_name)) "Nested CV" else "MCCV"
  key    <- sub("^4way_(cv_)?", "", run_name)
  ds     <- if (key %in% names(dataset_display_names)) dataset_display_names[[key]] else key
  paste0(ds, "  ·  ", scheme)
}

dataset_names <- configs[[use_case]]$datasets
y_limits      <- configs[[use_case]]$y_limits
ytext <- configs[[use_case]]$ytext
lower_is_better <- configs[[use_case]]$lower_is_better

excluded_splitters <- c("opdis_with_rand_test","twinning_with_rand_test", "sbss_with_rand_test")
excluded_metrics   <- c("tuning_perf")

# Ordering and name fixes for x-axis consistency
splitter_order <- c("random", 
                    "stratified",
                    "opdis", 
                    "twinning",
                    "twinning no target", 
                    "dps", 
                    "dps no target",
                    "sbss",
                    "sbss no target")
splitter_name_fixes <- c("random_strat" = "stratified", 
                         "twinning_no_target" = "twinning no target",
                         "dps_no_target" = "dps no target",
                         "sbss_no_target" = "sbss no target")

# --------------------------------------------------------------
# Performance Plot Function (Boxplots)
# --------------------------------------------------------------
plot_model_performance <- function(results, error_val, subtitle_text, limits, ytext) {
  lower <- limits[1]
  upper <- limits[2]
  
  #range_span <- upper - lower
  #tick_interval <- if (range_span <= 0.25) 0.02 else if (range_span <= 0.5) 0.05 else 0.1
  
  results_long <- results %>%
    mutate(splitter_type = recode(splitter_type, !!!splitter_name_fixes)) %>%
    pivot_longer(
      cols = c(test_perf, secret_perf, tuning_perf),
      names_to = "metric",
      values_to = "performance"
    ) %>%
    filter(!splitter_type %in% excluded_splitters,
           !metric %in% excluded_metrics) %>% 
    mutate(
      metric = factor(metric, levels = intersect(c("tuning_perf", "test_perf", "secret_perf"), unique(metric))),
      splitter_type = factor(splitter_type, levels = union(splitter_order, unique(splitter_type)))
    )
  
  p <- ggplot(results_long, aes(x = splitter_type, y = performance, fill = metric)) +
    geom_boxplot(
      alpha = 0.175,
      colour = scales::alpha("black", 0.175),
      outlier.shape = NA, 
      width = 0.7,
      position = position_dodge(width = 0.7)
    ) +
    stat_summary(
      aes(group = metric, color = metric, linetype = metric), 
      fun = median, 
      geom = "line", 
      linewidth = 1.6,
      position = position_dodge(width = 0.7)
    ) +
    scale_linetype_manual(values = c("solid", "solid"), labels = c("Inner Test", "External Holdout")) +
    facet_wrap(~model_type, nrow = 1) + 
    theme_minimal() +
    scale_fill_brewer(palette = "Pastel1", labels = c("Inner Test", "External Holdout")) +
    scale_color_brewer(palette = "Set1", labels = c("Inner Test", "External Holdout")) +
    scale_y_continuous(
      breaks = pretty(c(lower, upper), n = 8)
    ) +
    coord_cartesian(ylim = c(lower, upper), expand = FALSE) +
    labs(
      subtitle = subtitle_text,
      x = "",
      y = ytext,
      fill = "Evaluation set",
      color = "Evaluation set",
      linetype = "Evaluation set"
    ) +
    theme(
      plot.subtitle = element_text(size = 14, face = "bold", hjust = 0.5, margin = margin(b = 4)),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 13, face = "bold"),
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 13, face = "bold"),
      legend.text = element_text(size = 11),
      legend.position = "bottom",
      plot.margin = margin(6, 6, 6, 6, "pt")
    )
  
  if (!is.null(error_val) && !is.na(error_val)) {
    p <- p + geom_hline(
      yintercept = error_val, 
      linetype = "dashed", 
      color = "grey40", 
      linewidth = 0.8
    )
  }
  
  return(p)
}

# --------------------------------------------------------------
# Variance Plot Function (IQR Lines)
# --------------------------------------------------------------
plot_model_variance <- function(results, subtitle_text, limits, ytext) {
  # Compute IQR (Q3 - Q1) per splitter x metric x model_type
  variance_summary <- results %>%
    mutate(splitter_type = recode(splitter_type, !!!splitter_name_fixes)) %>%
    pivot_longer(
      cols = c(test_perf, secret_perf),
      names_to = "metric",
      values_to = "performance"
    ) %>%
    filter(!splitter_type %in% excluded_splitters,
           !metric %in% excluded_metrics) %>%
    group_by(model_type, splitter_type, metric) %>%
    summarise(
      q1 = quantile(performance, 0.25, na.rm = TRUE, names = FALSE),
      q3 = quantile(performance, 0.75, na.rm = TRUE, names = FALSE),
      .groups = "drop"
    ) %>%
    mutate(
      iqr = q3 - q1,
      metric = factor(metric, levels = c("test_perf", "secret_perf")),
      splitter_type = factor(splitter_type, levels = union(splitter_order, unique(splitter_type)))
    )
  
  metric_colors <- c(test_perf = "red", secret_perf = "blue")
  metric_labels <- c(test_perf = "Inner Test", secret_perf = "External Holdout")
  
  p <- ggplot(variance_summary, aes(x = splitter_type, y = iqr, color = metric, group = metric)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2.5) +
    facet_wrap(~model_type, nrow = 1) +
    theme_minimal() +
    scale_color_manual(values = metric_colors, labels = metric_labels) +
    scale_y_continuous(limits = limits) +
    labs(
      subtitle = subtitle_text,
      x = "",
      y = paste0("IQR of ", ytext),
      color = "Evaluation set"
    ) +
    theme(
      plot.subtitle = element_text(size = 14, face = "bold", hjust = 0.5, margin = margin(b = 4)),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 13, face = "bold"),
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 13, face = "bold"),
      legend.text = element_text(size = 11),
      legend.position = "bottom",
      plot.margin = margin(6, 6, 6, 6, "pt")
    )
  
  return(p)
}

# --------------------------------------------------------------
# Generate all Performance + Variance Plots
# --------------------------------------------------------------
all_plots <- list()
all_variance_plots <- list()
all_results <- list()

for (i in seq_along(dataset_names)) {
  current_run <- dataset_names[i]
  message("Generating panel component [", i, "/6]: ", current_run)
  
  exp_dir <- here::here("Results", current_run)
  config_path <- file.path(exp_dir, "config_used.yaml")
  
  config <- load_config(config_path) 
  results_list <- load_experiment_results(
    output_dir = exp_dir,
    result_names = c("experiment_4way")
  )
  results <- results_list$experiment_4way
  all_results[[i]] <- results
  
  cur_dataset <- do.call(config$dataset, list())
  error_val <- if (length(cur_dataset) >= 3 && "error_rate" %in% names(cur_dataset[[3]])) {
    cur_dataset[[3]]$error_rate
  } else {
    NULL 
  }
  
  # Performance Boxplot
  all_plots[[i]] <- plot_model_performance(
    results = results, 
    error_val = error_val, 
    subtitle_text = run_label(current_run),
    limits = y_limits[[i]],
    ytext = ytext
  )
}

# --------------------------------------------------------------
# Compute Pairwise Y-Limits for Variance Plots (Perfomance have manual once in config)
# (Ensures aligned scale across rows A&B, C&D, E&F)
# --------------------------------------------------------------
variance_y_limits <- list()

for (pair_idx in seq(1, length(dataset_names), by = 2)) {
  res1 <- all_results[[pair_idx]]
  res2 <- all_results[[pair_idx + 1]]
  
  calc_max_iqr <- function(res) {
    res %>%
      mutate(splitter_type = recode(splitter_type, !!!splitter_name_fixes)) %>%
      pivot_longer(cols = c(test_perf, secret_perf), names_to = "metric", values_to = "performance") %>%
      filter(!splitter_type %in% excluded_splitters, !metric %in% excluded_metrics) %>%
      group_by(model_type, splitter_type, metric) %>%
      summarise(iqr = quantile(performance, 0.75, na.rm = TRUE) - quantile(performance, 0.25, na.rm = TRUE), .groups = "drop") %>%
      pull(iqr) %>%
      max(na.rm = TRUE)
  }
  
  pair_max <- max(calc_max_iqr(res1), calc_max_iqr(res2))
  pair_lim <- c(0, pair_max * 1.05) # headroom allowance
  
  variance_y_limits[[pair_idx]]     <- pair_lim
  variance_y_limits[[pair_idx + 1]] <- pair_lim
}

# Generate Variance Plots with Pair-Aligned Y-Limits
for (i in seq_along(dataset_names)) {
  all_variance_plots[[i]] <- plot_model_variance(
    results = all_results[[i]],
    subtitle_text = run_label(dataset_names[i]),
    limits = variance_y_limits[[i]],
    ytext = ytext
  )
}

# --------------------------------------------------------------
# Export Summary Statistics for All Panels
# --------------------------------------------------------------
summary_output_dir <- here::here("Results", "Combined_Panels", "summary_stats")
if (!dir.exists(summary_output_dir)) dir.create(summary_output_dir, recursive = TRUE)

all_summaries <- list()

for (i in seq_along(dataset_names)) {
  current_run <- dataset_names[i]
  results <- all_results[[i]]
  
  summary_df <- results %>%
    mutate(splitter_type = recode(splitter_type, !!!splitter_name_fixes)) %>%
    pivot_longer(
      cols = c(test_perf, secret_perf, tuning_perf),
      names_to = "metric",
      values_to = "performance"
    ) %>%
    filter(!splitter_type %in% excluded_splitters,
           !metric %in% excluded_metrics) %>%
    group_by(model_type, splitter_type, metric) %>%
    dplyr::summarise(
      n              = n(),
      mean           = mean(performance,     na.rm = TRUE),
      median         = median(performance,   na.rm = TRUE),
      sd             = sd(performance,       na.rm = TRUE),
      q25            = quantile(performance, 0.25, na.rm = TRUE),
      q75            = quantile(performance, 0.75, na.rm = TRUE),
      iqr            = quantile(performance, 0.75, na.rm = TRUE) - quantile(performance, 0.25, na.rm = TRUE),
      whisker_bottom = min(performance[performance >= (quantile(performance, 0.25) - 1.5 * IQR(performance))]),
      whisker_top    = max(performance[performance <= (quantile(performance, 0.75) + 1.5 * IQR(performance))]),
      min            = min(performance,      na.rm = TRUE),
      max            = max(performance,      na.rm = TRUE),
      .groups        = "drop"
    ) %>%
    mutate(dataset = current_run, panel = LETTERS[i])
  
  # Gap between inner test and external holdout (per model x splitter).
  # Positive = inner test estimate is optimistic.
  # gap_rel_pct is relative to the external holdout median.
  gap_df <- summary_df %>%
    dplyr::select(model_type, splitter_type, metric, median) %>%
    tidyr::pivot_wider(names_from = metric, values_from = median) %>%
    dplyr::mutate(
      gap_abs     = if (lower_is_better) secret_perf - test_perf else test_perf - secret_perf,
      gap_rel_pct = 100 * gap_abs / secret_perf
    ) %>%
    dplyr::select(model_type, splitter_type, gap_abs, gap_rel_pct)
  
  summary_df <- dplyr::left_join(summary_df, gap_df, by = c("model_type", "splitter_type"))
  
  all_summaries[[i]] <- summary_df
  
  write.csv(
    summary_df,
    file = file.path(summary_output_dir, paste0("summary_panel_", LETTERS[i], "_", current_run, ".csv")),
    row.names = FALSE
  )
}

combined_summary <- bind_rows(all_summaries)
write.csv(
  combined_summary,
  file = file.path(summary_output_dir, "summary_ALL_panels.csv"),
  row.names = FALSE
)

message("Summary stats saved to:\n -> ", summary_output_dir)

# --------------------------------------------------------------
# Assemble and Save Performance Grid Panel
# --------------------------------------------------------------
final_panel <- wrap_plots(all_plots, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = 'A',
    title = "Performance by splitting strategy",
    subtitle = "",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 13, hjust = 0.5),
      legend.position = "bottom"
    )
  ) & theme(
    legend.title = element_text(size = 13, face = "bold"),
    legend.text  = element_text(size = 11)
  )

output_dir <- here::here("Results", "Combined_Panels")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

output_file <- file.path(output_dir, "optimized_publication_panel.png")
ggsave(
  filename = output_file, 
  plot = final_panel, 
  width = 14, 
  height = 18, 
  dpi = 300
)

# --------------------------------------------------------------
# Assemble and Save Variance Grid Panel (IQR)
# --------------------------------------------------------------
final_variance_panel <- wrap_plots(all_variance_plots, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = 'A',
    title = "Performance variability (IQR) by splitting strategy",
    subtitle = "",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 13, hjust = 0.5),
      legend.position = "bottom"
    )
  ) & theme(
    legend.title = element_text(size = 13, face = "bold"),
    legend.text  = element_text(size = 11)
  )

variance_output_file <- file.path(output_dir, "optimized_publication_variance_panel.png")
ggsave(
  filename = variance_output_file, 
  plot = final_variance_panel, 
  width = 14, 
  height = 18, 
  dpi = 300
)

message("Finished! Saved generated panels:\n -> ", output_file, "\n -> ", variance_output_file)