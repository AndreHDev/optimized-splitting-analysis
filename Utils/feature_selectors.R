library(randomForest)
library(iml)
library(parallel)
library(here)

source(here::here("Utils", "normalization.R"))
source(here::here("Utils", "models.R"))
source(here::here("Utils", "scoring_functions.R"))

# Main function
run_feature_selection <- function(data,
                                  target,
                                  methods          = c("random_forest", "mann_whitney"),
                                  fs_repeats       = 1000,
                                  splitter_repeats = 1000,
                                  seed             = 1234,
                                  splitter_fn      = NULL) {
  if (is.null(splitter_fn)) {
    run_repeated_no_split(data, target, methods, fs_repeats, seed)
  } else {
    run_with_splits(data, target, methods,
                    fs_repeats, splitter_repeats, seed, splitter_fn)
  }
}


# Repeat with no split
run_repeated_no_split <- function(data, target, methods, n_repeats, seed_start) {
  norm <- normalize_dataset(data, target)
  X    <- norm[, !(names(norm) %in% target)]
  y    <- norm[[target]]
  run_repeated_normalized(X, y, methods, target, n_repeats, seed_start)
}


# Repeat with split
run_with_splits <- function(data, target, methods,
                            fs_repeats, splitter_repeats, seed, splitter_fn) {
  split_results <- mclapply(seq_len(splitter_repeats), function(i) {
    iter_seed <- seed + i * 100000L
    ds        <- splitter_fn(data, target, seed = iter_seed)
    # Normalize splits
    ds        <- normalize_split(ds, target)
    
    X_train <- ds$train[, !(names(ds$train) %in% target)]
    y_train <- ds$train[[target]]
    X_test  <- ds$test[,  !(names(ds$test)  %in% target)]
    y_test  <- ds$test[[target]]
    run_repeated_normalized(X_train, y_train, methods, target,
                            fs_repeats, iter_seed, X_test, y_test)
  },mc.cores = detectCores() - 1)# 
  
  # Flatten into the shape aggregate_scores expects: [[i]][[method]]$ranking + $error
  flat <- mclapply(split_results, function(sr) {
    lapply(methods, function(m) {
      list(
        ranking = sr[[m]]$ranking,
        error   = sr[[m]]$performance$mean_error  # one number per split
      )
    }) |> setNames(methods)
  },mc.cores = detectCores() - 1)# 
  
  feature_names <- flat[[1]][[methods[1]]]$ranking$Feature
  aggregate_scores(flat, methods, feature_names)
}


# Run fs multiple times
run_repeated_normalized <- function(X_train, y_train, methods, target,
                                    n_repeats, seed_start,
                                    X_test = NULL, y_test = NULL) {
  results_list <- lapply(seq_len(n_repeats), function(i) {
    set.seed(seed_start + i)
    run_once(X_train, y_train, methods, target, X_test, y_test)
  })
  
  aggregate_scores(results_list, methods, colnames(X_train))
}


# Helper to call a fs algo once
run_once <- function(X_train, y_train, methods, target,
                     X_test = NULL, y_test = NULL) {
  results <- list()
  if ("random_forest" %in% methods) {
    results$random_forest <- fs_random_forest(X_train, y_train, X_test, y_test, target)
  }
  if ("mann_whitney" %in% methods) {
    results$mann_whitney <- fs_mann_whitney(X_train, y_train, X_test, y_test)
  }
  if ("spearman" %in% methods) {
    results$spearman <- fs_spearman(X_train, y_train, X_test, y_test)
  }
  results
}


# Data aggregation helper
SORT_DIRECTION <- list(random_forest = "desc", mann_whitney = "asc", spearman = "asc")
aggregate_scores <- function(results_list, methods, feature_names) {
  n <- length(results_list)
  
  lapply(methods, function(method) {
    score_mat <- matrix(0, nrow = length(feature_names), ncol = n,
                        dimnames = list(feature_names, NULL))
  
    errors    <- vector("numeric", n)
    
    for (i in seq_len(n)) {
      entry <- results_list[[i]][[method]]
      sv    <- setNames(entry$ranking$Score, entry$ranking$Feature)
      
      score_mat[, i]    <- sv[feature_names]
      errors[i] <- if (is.null(entry$error)) NA_real_ else entry$error
    }
    
    ranking_df <- data.frame(
      Feature = feature_names,
      Score   = rowMeans(score_mat),
      SD      = apply(score_mat, 1, sd),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
    
    ranking_df <- if (SORT_DIRECTION[[method]] == "asc") {
      ranking_df[order(ranking_df$Score), ]
    } else {
      ranking_df[order(-ranking_df$Score), ]
    }
    
    performance <- if (all(is.na(errors))) NULL else {
      list(mean_error = mean(errors, na.rm = TRUE),
           sd_error   = sd(errors,   na.rm = TRUE))
    }
    
    list(ranking = ranking_df, performance = performance)
  }) |> setNames(methods)
}

# Feature Selection Methods -----------------------------------------------

# Random Forest feature importance
fs_random_forest <- function(X_train, y_train, X_test = NULL, y_test = NULL, target = "target") {
  train_df  <- cbind(X_train, setNames(data.frame(y_train), target))
  rf_model  <- train_rf_model(train_df, target)
  predictor <- Predictor$new(rf_model, data = X_train, y = y_train)
  imp       <- FeatureImp$new(predictor,
                              loss          = if (is.factor(y_train)) "ce" else "mse",
                              compare       = "difference",
                              n.repetitions = 5)
  
  ranking <- imp$results[order(-imp$results$importance), c("feature", "importance")]
  colnames(ranking) <- c("Feature", "Score")
  
  error <- if (!is.null(X_test) && !is.null(y_test)) {
    test_df <- cbind(X_test, setNames(data.frame(y_test), target))
    if (is.factor(y_train)) {
      # Classification
      probs <- predict_rf(rf_model, test_df, target)
      balanced_accuracy(probs, y_test)
    } else {
      # Regression: RMSE
      preds <- predict(rf_model, newdata = test_df)
      sqrt(mean((y_test - preds)^2))
    }
  } else {
    NULL
  }
  
  list(ranking = ranking, error = error)
}

# Mann-Whitney U test feature ranking
fs_mann_whitney <- function(X_train, y_train, X_test = NULL, y_test = NULL) {
  if (!is.factor(y_train) || length(unique(y_train)) != 2) {
    stop("Mann-Whitney U test only supports binary classification.")
  }
  
  scores <- sapply(names(X_train), function(feature) {      
    wilcox.test(X_train[[feature]] ~ y_train)$p.value
  })
  ranking <- data.frame(
    Feature = names(scores),
    Score   = as.numeric(scores),
    stringsAsFactors = FALSE,
    row.names = NULL
  ) |> (\(df) df[order(df$Score), ])()
  
  list(ranking = ranking, error = NULL)
}

# Spearman feature selection for regression
fs_spearman <- function(X_train, y_train, X_test = NULL, y_test = NULL) {
  if (!is.numeric(y_train)) {
    stop("Spearman filter requires a numeric target.")
  }
  
  scores <- sapply(names(X_train), function(feature) {
    suppressWarnings(
      cor.test(X_train[[feature]], y_train,
               method = "spearman", exact = FALSE)$p.value
    )
  })
  
  ranking <- data.frame(
    Feature = names(scores),
    Score   = as.numeric(scores),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  ranking <- ranking[order(ranking$Score), ]   # small p-value = more important
  
  list(ranking = ranking, error = NULL)
}
