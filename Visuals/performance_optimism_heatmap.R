# ==============================================================
# Heatmap: optimism of the internal test estimate vs. outer holdout
#   cell value = how much BETTER the inner test set looked than the
#   outer holdout (positive = optimistic internal estimate)
#   Panel A and B: classification  -> percentage points (misclassification error / balanced accuracy)
#   Panel C: regression      -> % of sd(y) 
# ==============================================================

library(here)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(patchwork)
library(scales)

# Diverging colours (deliberately NOT red/blue, which the boxplot figures use for inner test / holdout)
col_low  <- "#2166AC"   
col_high <- "#B2182B"  

source(here::here("Utils", "my_utils.R"))
source(here::here("Datasets", "datasets.R"))

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
recode    <- dplyr::recode

# --------------------------------------------------------------
# 1. Settings
# --------------------------------------------------------------
reg_unit    <- "sigma"  # "sigma": gap in % of sd(y) for regression
clip_pp     <- 6        # colour limit classification (percentage points), values beyond are squished
clip_sigma  <- 3        # colour limit regression

show_values <- TRUE     # print the plotted value in each cell

excluded_splitters <- c("opdis_with_rand_test", "twinning_with_rand_test", "sbss_with_rand_test")

splitter_order <- c("random", "stratified", "opdis",
                    "twinning", "twinning no target",
                    "dps", "dps no target",
                    "sbss", "sbss no target")
splitter_name_fixes <- c("random_strat"       = "stratified",
                         "twinning_no_target" = "twinning no target",
                         "dps_no_target"      = "dps no target",
                         "sbss_no_target"     = "sbss no target")

# Adjust the left-hand side to the values actually used in `model_type`.
# Values that do not match are left unchanged.
model_fixes <- c("rf" = "RF", "lasso" = "Lasso", "svm" = "SVM",
                 "random_forest" = "RF", "RandomForest" = "RF")
model_order <- c("RF", "Lasso", "SVM")

# --------------------------------------------------------------
# 2. Which result folders / metrics
# --------------------------------------------------------------
datasets <- tribble(
  ~base,                  ~dataset,            ~metric, ~sigma_y,
  "synthetic_dataset1",   "Synthetic\nN=100",   "error", NA_real_,
  "synthetic_dataset2",   "Synthetic\nN=1,000", "error", NA_real_,
  "synthetic_dataset3",   "Synthetic\nN=5,000", "error", NA_real_,
  "phaeno_125_dataset",   "QST-Pain\nN=125",    "bacc",  NA_real_,
  "liver_dataset",        "ILPD\nN=579",        "bacc",  NA_real_,
  "cancer_dataset",       "WBCD\nN=569",        "bacc",  NA_real_,
  "bodyfat_dataset",      "BodyFat\nN=250",     "rmse",  8.27,
  "diabetes_dataset",     "Diabetes\nN=442",    "rmse",  77.1
)

specs <- bind_rows(
  datasets %>% mutate(framework = "MCCV",      dir = paste0("4way_",    base)),
  datasets %>% mutate(framework = "Nested CV", dir = paste0("4way_cv_", base))
) %>%
  mutate(task = if_else(metric == "rmse", "regression", "classification"))

# --------------------------------------------------------------
# 3. Load everything
# --------------------------------------------------------------
load_one <- function(dir, dataset, framework, metric, sigma_y, task, ...) {
  message("Loading ", dir)
  res <- load_experiment_results(
    output_dir   = here::here("Results", dir),
    result_names = c("experiment_4way")
  )$experiment_4way
  
  res %>%
    transmute(model_type, splitter_type, test_perf, secret_perf) %>%
    mutate(dataset = dataset, framework = framework, metric = metric,
           sigma_y = sigma_y, task = task)
}

raw <- pmap(specs, load_one) %>%
  bind_rows() %>%
  mutate(
    splitter_type = recode(splitter_type, !!!splitter_name_fixes),
    model_type    = recode(model_type, !!!model_fixes)
  ) %>%
  filter(!splitter_type %in% excluded_splitters)

# --------------------------------------------------------------
# 4. Optimism = how much better the inner test looked than the holdout
#    (difference of medians, as in the manuscript text)
# --------------------------------------------------------------
gap_fun <- function(test, secret, metric, sigma_y) {
  mt <- median(test,   na.rm = TRUE)
  ms <- median(secret, na.rm = TRUE)
  switch(metric,
         error = (ms - mt) * 100,                       # lower is better -> holdout - inner
         bacc  = (mt - ms) * 100,                       # higher is better -> inner - holdout
         rmse  = if (reg_unit == "sigma") {
           (ms - mt) / sigma_y * 100                    # in % of sd(y)
         } else {
           ((ms / sigma_y)^2 - (mt / sigma_y)^2) * 100  # = R2_inner - R2_holdout, in points
         }
  )
}

cell_stats <- function(df, metric, sigma_y) {
  tibble(n = nrow(df),
         median_inner   = median(df$test_perf,   na.rm = TRUE),
         median_holdout = median(df$secret_perf, na.rm = TRUE),
         sd_inner       = sd(df$test_perf,   na.rm = TRUE),
         sd_holdout     = sd(df$secret_perf, na.rm = TRUE),
         gap = gap_fun(df$test_perf, df$secret_perf, metric, sigma_y))
}

cells <- raw %>%
  group_by(task, dataset, framework, metric, sigma_y, model_type, splitter_type) %>%
  group_modify(~ cell_stats(.x, .y$metric, .y$sigma_y)) %>%
  ungroup() %>%
  mutate(gap_raw = gap)

# numbers behind the heatmap (-> Table 3 / supplement)
out_dir <- here::here("Results", "Combined_Panels")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(cells %>% mutate(dataset = gsub("\n", " ", dataset)),
          file.path(out_dir, "optimism_heatmap_values.csv"), row.names = FALSE)

# --------------------------------------------------------------
# 5. Heatmap function (one panel per task)
# --------------------------------------------------------------
make_heatmap <- function(d, fill_lab, limit, fmt = "%.1f", title = NULL, show_y = TRUE, show_strip = TRUE) {
  d <- d %>%
    mutate(
      dataset       = factor(dataset, levels = unique(datasets$dataset)),
      framework     = factor(framework, levels = c("MCCV", "Nested CV")),
      model_type    = factor(model_type, levels = union(model_order, unique(model_type))),
      splitter_type = factor(splitter_type, levels = splitter_order)
    ) %>%
    droplevels() %>%
    # make absent combinations explicit (e.g. DPS under MCCV) -> grey cells
    complete(framework, dataset, model_type, splitter_type)
  
  p <- ggplot(d, aes(x = model_type, y = splitter_type, fill = gap)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    # no padding inside the panels: tiles then fill the panel exactly like the grey strips do,
    # so the gap between datasets is the same for tiles and for strip boxes (set by panel.spacing)
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(limits = rev, expand = c(0, 0)) +
    scale_fill_gradient2(
      low = col_low, mid = "white", high = col_high, midpoint = 0,
      limits = c(-limit, limit), oob = squish, na.value = "grey85",
      name = fill_lab
    ) +
    facet_grid(framework ~ dataset, switch = "y") +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid       = element_blank(),
      strip.text       = element_text(face = "bold", size = 9),
      strip.text.y.left = element_text(angle = 0, hjust = 0.5),
      strip.background = element_rect(fill = "grey92", colour = NA),
      axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
      axis.text.y      = element_text(size = 10),
      plot.title       = element_text(face = "bold", size = 11, hjust = 0.5),
      panel.spacing    = unit(0.3, "lines"),
      legend.position  = "bottom",
      legend.key.width = unit(1.1, "cm"),
      legend.title     = element_text(size = 10)
    ) +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5))
  
  if (!show_y) {       # hide splitter labels (rows identical to the panel on the left)
    p <- p + theme(axis.text.y = element_blank())
  }
  if (!show_strip) {   # hide the MCCV / Nested CV strip on the left
    p <- p + theme(strip.text.y.left = element_blank(), strip.background.y = element_blank())
  }
  
  if (show_values) {
    p <- p +
      geom_text(aes(label = ifelse(is.na(gap), "", sub("^-(0\\.0+)$", "\\1", sprintf(fmt, gap))),
                    colour = !is.na(gap) & abs(gap) > 0.6 * limit),
                size = 2.6) +
      scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none")
  }
  p
}

# --------------------------------------------------------------
# 6. Build and save
# --------------------------------------------------------------
reg_unit_lab <- if (reg_unit == "sigma") "% of \u03c3_y" else "R\u00b2 points"
reg_label <- paste0( "Optimism (", reg_unit_lab, ")")
reg_limit <- if (reg_unit == "sigma") clip_sigma else clip_r2_pp
reg_fmt   <- "%.1f"

cls_label <- "Optimism (percentage points)"

p_syn <- make_heatmap(filter(cells, metric == "error"), cls_label, clip_pp,
                      title = "Synthetic (classification, misclassification rate)")
p_real <- make_heatmap(filter(cells, metric == "bacc"), cls_label, clip_pp,
                       title = "Real (classification, balanced accuracy)", show_y = FALSE, show_strip = FALSE)
p_reg <- make_heatmap(filter(cells, metric == "rmse"), reg_label, reg_limit, reg_fmt,
                      title = "Real (regression, RMSE)", show_strip = FALSE)

# widths proportional to number of columns: 3 x 3, 3 x 3 and 2 x 3 columns
# every panel keeps its own colour bar
final <- (p_syn + p_real + p_reg) +
  plot_layout(widths = c(3, 3, 2)) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "optimism_heatmap.png"),
       final, width = 17, height = 7.5, dpi = 300)

message("Saved to ", out_dir)