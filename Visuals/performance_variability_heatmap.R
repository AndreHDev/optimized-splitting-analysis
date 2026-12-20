# ==============================================================
# Heatmap: variability of performance estimates relative to random splitting
#   cell value = IQR (Q3 - Q1 over repetitions) of a splitter MINUS the IQR of
#                random splitting in the same dataset / model / framework
#                (absolute difference: percentage points for classification,
#                 % of sd(y) for regression - same units as the optimism heatmap)
#   For every model two sub-columns: inner test | outer holdout
#   Panel A: synthetic (misclassificaitonerror)  Panel B: real classification (balanced accuracy)
#   Panel C: regression (RMSE)
# ==============================================================

library(here)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(patchwork)
library(scales)

col_low  <- "#1B7837"   # green  = lower (less optimistic / less variable)
col_high <- "#d01c8b"   # magenta = higher (more optimistic / more variable)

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
value_mode      <- "diff" # "diff": absolute IQR difference vs. random (pp / % of sd(y))
# "pct":  relative IQR change vs. random in %
clip_diff       <- 6      # colour limit for value_mode = "diff" (pp or % of sd(y))
clip_ratio      <- 2      # colour limit for value_mode = "pct": halving (-50%) / doubling (+100%)
show_values     <- TRUE   # print the value in each cell
keep_random_row <- FALSE  # random is 0% by definition; TRUE keeps it as a (white) reference row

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
# 2. Which result folders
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
)

# --------------------------------------------------------------
# 3. Load everything
# --------------------------------------------------------------
load_one <- function(dir, dataset, framework, metric, ...) {
  message("Loading ", dir)
  res <- load_experiment_results(
    output_dir   = here::here("Results", dir),
    result_names = c("experiment_4way")
  )$experiment_4way
  
  res %>%
    transmute(model_type, splitter_type, test_perf, secret_perf) %>%
    mutate(dataset = dataset, framework = framework, metric = metric)
}

raw <- pmap(specs, load_one) %>%
  bind_rows() %>%
  mutate(
    splitter_type = recode(splitter_type, !!!splitter_name_fixes),
    model_type    = recode(model_type, !!!model_fixes)
  ) %>%
  filter(!splitter_type %in% excluded_splitters)

# --------------------------------------------------------------
# 4. IQR per cell (Q3 - Q1, same definition as in the boxplot/IQR figures)
#    and its change relative to random splitting
# --------------------------------------------------------------
cells <- raw %>%
  group_by(dataset, framework, metric, model_type, splitter_type) %>%
  summarise(
    n              = n(),
    iqr_inner      = quantile(test_perf,   0.75, na.rm = TRUE, names = FALSE) -
      quantile(test_perf,   0.25, na.rm = TRUE, names = FALSE),
    iqr_holdout    = quantile(secret_perf, 0.75, na.rm = TRUE, names = FALSE) -
      quantile(secret_perf, 0.25, na.rm = TRUE, names = FALSE),
    n_unique_inner = n_distinct(round(test_perf, 8)),   # many repeated values = near-identical splits
    .groups = "drop"
  )

base <- cells %>%
  filter(splitter_type == "random") %>%
  select(dataset, framework, model_type, rand_inner = iqr_inner, rand_holdout = iqr_holdout)

cells <- cells %>%
  left_join(base, by = c("dataset", "framework", "model_type")) %>%
  left_join(select(datasets, dataset, sigma_y), by = "dataset") %>%
  mutate(
    # unit of the absolute difference: pp for classification, % of sd(y) for regression
    unit          = ifelse(metric == "rmse", 100 / sigma_y, 100),
    diff_inner    = (iqr_inner   - rand_inner)   * unit,
    diff_holdout  = (iqr_holdout - rand_holdout) * unit,
    ratio_inner   = iqr_inner   / rand_inner,
    ratio_holdout = iqr_holdout / rand_holdout,
    pct_inner     = (ratio_inner   - 1) * 100,
    pct_holdout   = (ratio_holdout - 1) * 100
  )

if (!keep_random_row) cells <- filter(cells, splitter_type != "random")

# numbers behind the heatmap (-> table / supplement)
out_dir <- here::here("Results", "Combined_Panels")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(cells %>% mutate(dataset = gsub("\n", " ", dataset)),
          file.path(out_dir, "variance_heatmap_values.csv"), row.names = FALSE)

# long format: one row per cell and role (inner / holdout)
long <- cells %>%
  select(dataset, framework, metric, model_type, splitter_type,
         diff_inner, diff_holdout, pct_inner, pct_holdout, ratio_inner, ratio_holdout) %>%
  pivot_longer(c(diff_inner, diff_holdout, pct_inner, pct_holdout, ratio_inner, ratio_holdout),
               names_to = c(".value", "role"), names_sep = "_") %>%
  mutate(
    ratio = ifelse(is.finite(ratio), ratio, NA_real_),
    pct   = ifelse(is.finite(pct),   pct,   NA_real_),
    lr    = log2(pmax(ratio, 1e-3)),      # log scale for "pct": halving and doubling equally far from 0
    # what is coloured / printed
    fill_val  = if (value_mode == "diff") diff else lr,
    label_val = if (value_mode == "diff") diff else pct
  )

# --------------------------------------------------------------
# 5. Heatmap function (one panel per task)
# --------------------------------------------------------------
lim <- log2(clip_ratio)
label_fmt <- if (value_mode == "diff") "%.1f" else "%.0f"
brk <- c(0.5, 0.75, 1, 1.5, 2)
brk <- brk[abs(log2(brk)) <= lim + 1e-9]
brk_labels <- ifelse(brk == 1, "0%", sprintf("%+.0f%%", (brk - 1) * 100))

make_heatmap <- function(d, fill_lab, title = NULL, show_y = TRUE, show_strip = TRUE) {
  d <- d %>%
    mutate(
      dataset       = factor(dataset, levels = unique(datasets$dataset)),
      framework     = factor(framework, levels = c("MCCV", "Nested CV")),
      model_type    = factor(model_type, levels = union(model_order, unique(model_type))),
      role          = factor(role, levels = c("inner", "holdout")),
      splitter_type = factor(splitter_type, levels = splitter_order)
    ) %>%
    droplevels() %>%
    # make absent combinations explicit (e.g. DPS under MCCV) -> grey cells
    complete(framework, dataset, model_type, role, splitter_type)
  
  col_levels <- as.vector(t(outer(levels(d$model_type), levels(d$role), paste)))
  d <- d %>% mutate(col = factor(paste(model_type, role), levels = col_levels))
  
  limit <- if (value_mode == "diff") clip_diff else lim
  
  p <- ggplot(d, aes(x = col, y = splitter_type, fill = fill_val)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    # solid line between the models (the thin white gap inside a model keeps the inner|holdout pair together)
    geom_vline(xintercept = seq(2.5, by = 2, length.out = nlevels(d$model_type) - 1),
               colour = "grey25", linewidth = 0.5, linetype = "solid") +
    # no padding inside the panels: tiles then fill the panel exactly like the grey strips do,
    # so the gap between datasets is the same for tiles and for strip boxes (set by panel.spacing)
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(limits = rev, expand = c(0, 0)) +
    (if (value_mode == "diff") {
      scale_fill_gradient2(
        low = col_low, mid = "white", high = col_high, midpoint = 0,
        limits = c(-limit, limit), oob = squish, na.value = "grey85", name = fill_lab)
    } else {
      scale_fill_gradient2(
        low = col_low, mid = "white", high = col_high, midpoint = 0,
        limits = c(-limit, limit), oob = squish, na.value = "grey85",
        breaks = log2(brk), labels = brk_labels, name = fill_lab)
    }) +
    facet_grid(framework ~ dataset, switch = "y") +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid        = element_blank(),
      strip.text        = element_text(face = "bold", size = 9),
      strip.text.y.left = element_text(angle = 0, hjust = 0.5),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      axis.text.x       = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
      axis.text.y       = element_text(size = 10),
      plot.title        = element_text(face = "bold", size = 11, hjust = 0.5),
      panel.spacing     = unit(0.3, "lines"),
      legend.position   = "bottom",
      legend.key.width  = unit(1.1, "cm"),
      legend.title      = element_text(size = 10)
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
      geom_text(aes(label = ifelse(is.na(label_val), "",
                                   sub("^-(0\\.?0*)$", "\\1", sprintf(label_fmt, label_val))),
                    colour = !is.na(fill_val) & abs(fill_val) > 0.6 * limit),
                size = 2.3) +
      scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none")
  }
  p
}

# --------------------------------------------------------------
# 6. Build and save
# --------------------------------------------------------------
lab_cls <- if (value_mode == "diff") "IQR difference vs. random (pp)" else "IQR change vs. random"
lab_reg <- if (value_mode == "diff") "IQR difference vs. random (% of \u03c3_y)" else "IQR change vs. random"

p_syn  <- make_heatmap(filter(long, metric == "error"), lab_cls,
                       title = "Synthetic (classification, error)")
p_real <- make_heatmap(filter(long, metric == "bacc"), lab_cls,
                       title = "Real (classification, balanced accuracy)",
                       show_y = FALSE, show_strip = FALSE)
p_reg  <- make_heatmap(filter(long, metric == "rmse"), lab_reg,
                       title = "Real (regression, RMSE)", show_strip = FALSE)

# widths proportional to number of columns: 3 x 6, 3 x 6 and 2 x 6 columns
final <- (p_syn + p_real + p_reg) +
  plot_layout(widths = c(3, 3, 2)) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "variance_heatmap.png"),
       final, width = 19, height = 7.5, dpi = 300)

message("Saved to ", out_dir)