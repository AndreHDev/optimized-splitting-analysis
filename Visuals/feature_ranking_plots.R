# ==============================================================
# Description:
#   Computes feature ranking stability (Kendall's tau, ABC analysis
#   with weighted kappa) for a given feature selection experiment
#   and saves the summary table.
# ==============================================================

library(here)
library(dplyr)
library(cABCanalysis)
library(psych)

source(here::here("Utils", "my_utils.R"))

# ----------------------------------------------------------
# Helper functions
# ----------------------------------------------------------
compare_rankings <- function(df1, df2, label_df1, label_df2) {
  stopifnot(all(c("Feature", "Score", "SD") %in% colnames(df1)))
  stopifnot(all(c("Feature", "Score", "SD") %in% colnames(df2)))
  if (!setequal(df1$Feature, df2$Feature)) {
    stop("The feature sets in both rankings do not match exactly.")
  }
  
  # Rank df1 (descending score)
  df1 <- df1 %>% mutate(Rank = rank(-Score, ties.method = "average"))
  
  # Rank df2 and align it with the feature order of df1
  df2 <- df2 %>%
    mutate(Rank = rank(-Score, ties.method = "average")) %>%
    arrange(match(Feature, df1$Feature))
  
  df1$Type <- label_df1
  df2$Type <- label_df2
  
  list(df1, df2)
}

abc_to_df <- function(abc_obj) {
  data.frame(
    feature  = c(names(abc_obj$Aind), names(abc_obj$Bind), names(abc_obj$Cind)),
    category = c(rep("A", length(abc_obj$Aind)),
                 rep("B", length(abc_obj$Bind)),
                 rep("C", length(abc_obj$Cind))),
    stringsAsFactors = FALSE
  )
}

build_abc_comparison <- function(abc1, abc2) {
  df <- merge(abc_to_df(abc1), abc_to_df(abc2),
              by = "feature", suffixes = c("_1", "_2"))
  df$category_1 <- factor(df$category_1, levels = c("A", "B", "C"))
  df$category_2 <- factor(df$category_2, levels = c("A", "B", "C"))
  df
}

# Kendall's tau between the two rankings
kendall_comparison <- function(comp) {
  res <- cor.test(comp[[1]]$Rank, comp[[2]]$Rank, method = "kendall")
  list(tau = unname(res$estimate), p.value = res$p.value)
}

# Score used for the ABC analysis.
# p-values -> -log10(p), floored so tiny p-values do not become Inf.
# (1 - p would saturate at exactly 1 for p < ~1e-16 and make all features tie.)
abc_score <- function(ranking, p_value) {
  s <- ranking$Score
  if (p_value) s <- -log10(pmax(s, 1e-300))
  names(s) <- ranking$Feature
  s
}

safe_kappa <- function(abc_cmp) {
  tryCatch({
    k <- psych::cohen.kappa(abc_cmp[, c("cat1_num", "cat2_num")])
    c(k$weighted.kappa,
      k$confid["weighted kappa", "lower"],
      k$confid["weighted kappa", "upper"])
  }, error = function(e) c(NA_real_, NA_real_, NA_real_))
}

method_specs <- list(
  random_forest = list(label = "Random Forest",        p_value = FALSE),
  mann_whitney  = list(label = "Mann-Whitney U",       p_value = TRUE),
  pearson       = list(label = "Pearson correlation",  p_value = TRUE),
  spearman      = list(label = "Spearman correlation", p_value = TRUE)
)

# Everything for one method x one splitter; returns one table row (or NULL)
process_method <- function(method, spec, res_nosplit, res_split, splitter_name) {
  if (is.null(res_nosplit[[method]]) || is.null(res_split[[method]])) {
    cat(sprintf("%s results not found - skipping.\n", spec$label))
    return(NULL)
  }
  cat(sprintf("\n--- %s ---\n", spec$label))
  
  comp <- compare_rankings(res_nosplit[[method]]$ranking,
                           res_split[[method]]$ranking,
                           "No Split", splitter_name)
  
  # Kendall's tau on the rankings
  kt <- kendall_comparison(comp)
  cat(sprintf("Kendall tau = %.3f (p = %.3e)\n", kt$tau, kt$p.value))
  
  # ABC analysis + weighted kappa
  abc1 <- cABCanalysis::cABC_analysis(
    abc_score(res_nosplit[[method]]$ranking, spec$p_value), PlotIt = FALSE)
  abc2 <- cABCanalysis::cABC_analysis(
    abc_score(res_split[[method]]$ranking,   spec$p_value), PlotIt = FALSE)
  
  cmp <- build_abc_comparison(abc1, abc2)
  cmp$cat1_num <- as.numeric(factor(cmp$category_1, levels = c("C", "B", "A")))
  cmp$cat2_num <- as.numeric(factor(cmp$category_2, levels = c("C", "B", "A")))
  kap <- safe_kappa(cmp)
  
  perf <- res_split[[method]]$performance
  data.frame(
    Splitter  = splitter_name,
    Algorithm = spec$label,
    Tau       = kt$tau,
    P_Value   = kt$p.value,
    Kappa     = kap[1],
    Kappa_LCI = kap[2],
    Kappa_UCI = kap[3],
    Perf_Mean = if (is.null(perf)) NA_real_ else perf$mean_error,
    Perf_SD   = if (is.null(perf)) NA_real_ else perf$sd_error,
    stringsAsFactors = FALSE
  )
}

# --------------------------
# Select experiment folder interactively
# --------------------------
experiment_name <- select_experiment_from_folder()
exp_dir <- here::here("Results", experiment_name)

# --------------------------
# Load config and results
# --------------------------
config <- load_config(file.path(exp_dir, "config_used.yaml"))

result_names <- c("fs_results_nosplit", paste0("fs_results_", config$splitter_fns))
fs_results_all <- load_experiment_results(output_dir = exp_dir, result_names = result_names)

fs_results_nosplit     <- fs_results_all$fs_results_nosplit
fs_results_by_splitter <- fs_results_all[paste0("fs_results_", config$splitter_fns)]

# Older classification configs have no "methods" entry -> their defaults
methods_used <- if (!is.null(config$methods)) config$methods else
  c("random_forest", "mann_whitney")

# --------------------------
# Loop over splitters and methods
# --------------------------
stability_metrics_df <- NULL

for (splitter_name in config$splitter_fns) {
  cat(sprintf("\n===== Splitter: %s =====\n", splitter_name))
  fs_results_split <- fs_results_by_splitter[[paste0("fs_results_", splitter_name)]]
  
  for (method in methods_used) {
    if (is.null(method_specs[[method]])) {
      stop("Method '", method, "' is not in method_specs - add it there.")
    }
    row <- process_method(method, method_specs[[method]],
                          fs_results_nosplit, fs_results_split, splitter_name)
    if (!is.null(row)) stability_metrics_df <- rbind(stability_metrics_df, row)
  }
}

# --------------------------
# Summary table (Table 3)
# --------------------------
if (!is.null(stability_metrics_df)) {
  stability_table <- stability_metrics_df %>%
    dplyr::mutate(
      `kendall tau (p value)`   = sprintf("%.3f (p = %.3e)", Tau, P_Value),
      `kappa weighted [95% CI]` = sprintf("%.3f [%.3f, %.3f]", Kappa, Kappa_LCI, Kappa_UCI),
      `performance (mean ± sd)` = ifelse(is.na(Perf_Mean), "N/A",
                                         sprintf("%.3f ± %.3f", Perf_Mean, Perf_SD))
    ) %>%
    dplyr::select(splitter = Splitter, method = Algorithm,
                  `kendall tau (p value)`, `kappa weighted [95% CI]`,
                  `performance (mean ± sd)`)
  
  print(stability_table, row.names = FALSE)
  
  out_file <- file.path(exp_dir, "stability_table.csv")
  write.csv(stability_table, out_file, row.names = FALSE, fileEncoding = "UTF-8")
  cat("\nSaved:", out_file, "\n")
}