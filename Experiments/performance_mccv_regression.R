# ==============================================================
# Description:
#  This experiment aims to compare our data splitting approach to others, with a
#  4-Way split (Hold out Test, then Training/Validation/Test from a splitter)
#  for REGRESSION tasks.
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
if (length(args) == 0) args <- c("diabetes_dataset")

# --------------------------
# Configuration parameters
# --------------------------
config <- list(
  experiment_name = "4WaySplit_Regression",
  commit = get_git_commit(),
  dataset = args[1],
  
  n_repeats = 100,
  n_tuning_repeats = 1,
  rf_params = expand.grid(ntree = c(100, 200, 300, 400, 500), mtry = c(1:5)),
  lasso_params = expand.grid(lambda = 10^seq(2, -4, length.out = 100)),
  svm_params = expand.grid(kernel = c("linear", "radial", "polynomial", "sigmoid"), stringsAsFactors = FALSE),
  train_size = 0.7,
  val_size = 0.15,
  test_size = 0.15,
  scoring_func = "rmse",
  seed = 42
)

# --------------------------
# Create (or confirm) output directory
# --------------------------
config$output_dir <- here("Results", paste0("4way_", args[1]))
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
  random = split_random_with_val,
  opdis = split_opdis_with_double_val,
  opdis_with_rand_test = split_opdis_with_rand_test,
  twinning = split_twinning_with_double_val,
  twinning_with_rand_test = split_twinning_with_rand_test,
  twinning_no_target = split_twinning_no_target_with_val,
  sbss = split_sbss_proportional,
  sbss_with_rand_test = split_sbss_proportional_random_test,
  sbss_no_target = split_sbss_proportional_no_target
)

models <- list(
  lasso = list(train = train_lasso_regression, predict = predict_lasso_regression),
  svm = list(train = train_svm_regression, predict = predict_svm_regression),
  rf = list(train = train_rf_regression, predict = predict_rf_regression)
)

# --------------------------
# Run experiment
# --------------------------
cat("Running model training for all splitters and models...\n")
paramters <- list(
  lasso = config$lasso_params,
  svm = config$svm_params,
  rf = config$rf_params
)

final <- train_models_four_way_mc_repeated_tune(data = cur_data,
                      target = cur_target,
                      splitters = splitters,
                      train_size = config$train_size,
                      val_size = config$val_size,
                      test_size = config$test_size,
                      models = models,
                      parameters = paramters,
                      scoring = all_scoring_functions[[config$scoring_func]],
                      seed = config$seed,
                      n_repeats = config$n_repeats,
                      n_tuning_repeats = config$n_tuning_repeats)

# --------------------------
# Save results
# --------------------------
results_list <- list(experiment_4way = final)
save_experiment_results(config$output_dir, results_list, config)
cat("Done")