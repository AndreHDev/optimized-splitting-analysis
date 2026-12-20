# ==============================================================
# Description:
#  This experiment aims to compare our data splitting approach to others, with a
#  4-Way split with cross validation
# ==============================================================

# --------------------------
# Setup
# --------------------------
library(here)

source(here("Utils", "splitter.R"))
source(here("Utils", "models.R"))
source(here("Utils", "train.R"))
source(here("Datasets", "datasets.R"))
source(here("Utils", "my_utils.R"))
source(here("Utils", "scoring_functions.R"))

# Pick dataset to analyse
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- c("synthetic_dataset1")

# --------------------------
# Configuration parameters
# --------------------------
config <- list(
  experiment_name = "4WaySplitCV",
  commit = get_git_commit(),
  dataset = args[1],
  
  n_repeats = 100,
  rf_params = expand.grid(ntree = c(100, 200, 300, 400, 500),
                          mtry  = if (grepl("^synthetic", args[1])) c(1, 2) else 1:5),
  lasso_params = expand.grid(lambda = 10^seq(2, -4, length.out = 100)),
  svm_params = expand.grid(kernel = c("linear", "radial", "polynomial", "sigmoid"), stringsAsFactors = FALSE),
  k_folds = 8,
  scoring_func = if (grepl("^synthetic", args[1])) "bayes_score" else "balanced_accuracy",
  seed = 42
)

# --------------------------
# Create (or confirm) output directory
# --------------------------
config$output_dir <- here("Results", paste0("4way_cv_", args[1]))
create_output_directory(config$output_dir)

# --------------------------
# Load dataset
# --------------------------
cat("Loading dataset...\n")
cur_dataset <- do.call(config$dataset, list())
cur_data <- cur_dataset[[1]]
cur_target <- cur_dataset[[2]]

# --------------------------
# Define splitters and models
# --------------------------
splitters <- list(
  random = cv_split_random,
  stratified = cv_split_stratified,
  twinning = cv_split_twinning,
  twinning_no_target = cv_split_twinning_no_target,
  opdis = cv_split_opdis,
  dps = cv_split_dps,
  dps_no_target = cv_split_dps_no_target
)

models <- list(
  rf = list(train = train_rf_model, predict = predict_rf),
  lasso = list(train = train_lasso_model, predict = predict_lasso),
  svm = list(train = train_svm_model, predict = predict_svm)
)

# --------------------------
# Run experiment
# --------------------------
cat("Running model training for all splitters and models...\n")
paramters <- list(rf = config$rf_params, 
                  lasso = config$lasso_params,
                  svm = config$svm_params)

final <- train_models_four_way_mc_cv(data = cur_data,
                                                target = cur_target,
                                                splitters = splitters,
                                                k_folds = config$k_folds,
                                                models = models,
                                                parameters = paramters,
                                                scoring = all_scoring_functions[[config$scoring_func]],
                                                seed = config$seed,
                                                n_repeats = config$n_repeats)

# --------------------------
# Save results
# --------------------------
results_list <- list(experiment_4way = final)
save_experiment_results(config$output_dir, results_list, config)
cat("Done")
