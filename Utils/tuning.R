source(here::here("Utils", "normalization.R"))

# Splitting functions come from splitter.R
# Model see models.R: list(train=...,predict=...)
# Scoring: see scoring_functions.R
# How many times to rerun tuning for single model
tune_model <- function(train,
                       validation,
                       target,
                       model, 
                       parameter_grid, 
                       score_func,
                       n_iterations = 10 ) {
  results_list <- list()
  # Get score direction
  maximize <- isTRUE(attr(score_func, "maximize"))
  
  # Loop through every configuration in the grid
  for (i in 1:nrow(parameter_grid)) {
    params <- as.list(parameter_grid[i, , drop = FALSE])
    iteration_scores <- numeric(n_iterations)
    
    # Rerun same configuration n_iterations times
    for (j in 1:n_iterations) {
      
      # Train with current grid params
      fit <- do.call(model$train, c(list(train = train, target = target), params))
      # Predict
      preds <- model$predict(fit, validation, target)
      
      # Score: use scoring function
      iteration_scores[j] <- score_func(pred_probs = preds, true_labels = validation[[target]])
    }
    # Aggregate results after n_iterations
    results_list[[i]] <- data.frame(
      params, 
      mean_score = mean(iteration_scores),
      sd_score   = sd(iteration_scores)
    )
  }
  full_results <- do.call(rbind, results_list)
  
  # Identify the winning row based on direction of score
  best_row <- if (maximize) {
    full_results[which.max(full_results$mean_score), ]
  } else {
    full_results[which.min(full_results$mean_score), ]
  }
  
  # Extract ONLY the parameters into a clean list
  # We exclude the score columns specifically
  param_names <- names(parameter_grid)
  best_params_list <- as.list(best_row[param_names])
  
  # Create a separate performance object
  performance <- list(
    mean_score = best_row$mean_score,
    sd_score   = best_row$sd_score
  )
  
  return(list(
    best_params      = best_params_list, # Clean list of params
    best_performance = performance,      # The "score" of the winner
    full_grid        = full_results      # The whole history
  ))
}

tune_model_cv <- function(inner_folds,
                          target,
                          model,
                          parameter_grid,
                          score_func) {
  results_list <- list()
  # Get score direction
  maximize <- isTRUE(attr(score_func, "maximize"))
  
  # Loop through every configuration in the grid
  for (i in 1:nrow(parameter_grid)) {
    params <- as.list(parameter_grid[i, , drop = FALSE])
    fold_scores <- numeric(length(inner_folds))
    
    # Loop over each inner fold
    for (j in seq_along(inner_folds)) {
      
      # Build inner train and test from folds
      inner_test <- inner_folds[[j]]
      # Combine all folds into one df for actual training etc.
      inner_train <- as.data.frame(do.call(rbind, unname(inner_folds[-j])))
      
      # Normalize: fit on inner_train, apply to inner_test
      norm <- normalize_split(list(train = inner_train, test = inner_test), target = target)
      inner_train <- norm$train
      inner_test  <- norm$test
      
      # Train with current grid params
      fit <- do.call(model$train, c(list(train = inner_train, target = target), params))
      
      # Predict and score
      preds          <- model$predict(fit, inner_test, target)
      fold_scores[j] <- score_func(pred_probs = preds, true_labels = inner_test[[target]])
    }
    
    # Aggregate scores across inner folds
    results_list[[i]] <- data.frame(
      params,
      mean_score = mean(fold_scores),
      sd_score   = sd(fold_scores)
    )
  }
  
  full_results <- do.call(rbind, results_list)
  
  # Identify best parameter combination based on direction
  best_row <- if (maximize) {
    full_results[which.max(full_results$mean_score), ]
  } else {
    full_results[which.min(full_results$mean_score), ]
  }
  param_names  <- names(parameter_grid)
  best_params  <- as.list(best_row[param_names])
  
  performance <- list(
    mean_score = best_row$mean_score,
    sd_score   = best_row$sd_score
  )
  
  return(list(
    best_params      = best_params,
    best_performance = performance,
    full_grid        = full_results
  ))
}