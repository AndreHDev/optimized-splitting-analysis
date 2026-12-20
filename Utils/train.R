library(parallel)
library(pbmcapply)

source(here::here("Utils", "tuning.R"))
source(here::here("Utils", "normalization.R"))


train_models_four_way_mc_repeated_tune <- function(data, target, splitters, train_size, val_size, test_size,
                                     models, scoring, 
                                     seed, parameters, n_repeats, n_tuning_repeats,
                                     cores = detectCores() 
                                     ) { 
  
  # Task grid
  tasks <- expand.grid(
    split_name = names(splitters),
    repeat_idx = 1:n_repeats,
    stringsAsFactors = FALSE
  )

  # Actual training and evaluation
  all_results <- pbmclapply(1:nrow(tasks), function(task_id) {
    
    # Extract current task parameters
    split_name <- tasks$split_name[task_id]
    rep_idx    <- tasks$repeat_idx[task_id]
    splitter   <- splitters[[split_name]]
    
    current_seed <- seed + (rep_idx * 10000)
    set.seed(current_seed)
    
    # Generate split once per task
    split <- fourway_split_data_with_splitter(secret_size = 0.2, 
                                              split_func = splitter,
                                              data = data,
                                              target = target,
                                              seed = current_seed,
                                              train_size = train_size, 
                                              val_size = val_size,
                                              test_size = test_size)
    # Normalize
    split <- normalize_split(split, target = target)

    secret_test <- split$secret_test                                         
    train       <- split$train
    validation  <- split$validation
    test        <- split$test
    combined_train <- rbind(train, validation)
    
    task_model_results <- list()
    
    # Loop through models sequentially for this specific data split
    for (model_name in names(models)) {
      model <- models[[model_name]]
      parameter <- parameters[[model_name]]
      
      # Tune model
      tuning_res <- tune_model(train = train,
                               validation = validation,
                               target = target,
                               model = model,
                               parameter_grid = parameter,
                               score_func = scoring,
                               n_iterations = n_tuning_repeats)
      
      # Get best parameters
      best_parameter <- tuning_res$best_params
      
      # Train on train+validation test once
      fit <- do.call(model$train, c(
        list(train = combined_train, target = target), 
        best_parameter
      ))
      
      # Performance on test and secret test
      test_pred <- model$predict(fit, test, target)
      secret_test_pred <- model$predict(fit, secret_test, target)
      
      # Calculate scores
      test_score   <- scoring(test_pred, test[[target]])
      secret_score <- scoring(secret_test_pred, secret_test[[target]])

      res_entry <- data.frame(
        splitter_type = split_name,
        repeat_idx    = rep_idx,
        model_type    = model_name,
        test_perf     = test_score,
        secret_perf   = secret_score,
        tuning_perf   = tuning_res$best_performance$mean_score,
        tuning_sd     = tuning_res$best_performance$sd_score,
        params_used   = paste(names(best_parameter), best_parameter, sep=":", collapse=", ")
      )
      
      task_model_results[[length(task_model_results) + 1]] <- res_entry
    }
    
    # Combine the model results for this specific iteration
    return(do.call(rbind, task_model_results))
    
  },mc.cores = cores)#
  
  # Collapse all parallelized results into one master data frame
  final_table <- do.call(rbind, all_results)
  return(final_table)
}


train_models_four_way_mc_cv <- function(data, target, splitters, k_folds,
                                        models, scoring,
                                        seed, parameters, n_repeats,
                                        cores = detectCores()) {
  # One task per repeat x splitter; all folds are handled inside the task
  tasks <- expand.grid(
    repeat_idx = 1:n_repeats,
    split_name = names(splitters),
    stringsAsFactors = FALSE
  )
  
  all_results <- pbmclapply(1:nrow(tasks), function(task_id) {
    
    split_name <- tasks$split_name[task_id]
    rep_idx    <- tasks$repeat_idx[task_id]
    splitter   <- splitters[[split_name]]
    
    # Same seed for all splitters in a repeat
    current_seed <- seed + (rep_idx * 10000)
    set.seed(current_seed)
    
    # Secret test (20%) + k folds from the rest
    split <- fourway_split_data_with_splitter_cv(secret_size = 0.2,
                                                 split_func = splitter,
                                                 data = data,
                                                 target = target,
                                                 seed = current_seed,
                                                 k_folds = k_folds)
    secret_test <- split$secret_test
    all_folds   <- split[names(split) != "secret_test"]
    
    task_model_results <- list()
    
    # Outer CV: each fold is the test set once
    for (k in seq_len(k_folds)) {
      test  <- all_folds[[k]]
      train <- all_folds[-k]   # tuning does its inner CV on these
      
      for (model_name in names(models)) {
        model     <- models[[model_name]]
        parameter <- parameters[[model_name]]
        
        tune_res <- tune_model_cv(inner_folds = train,
                                  target = target,
                                  model = model,
                                  parameter_grid = parameter,
                                  score_func = scoring)
        
        full_train <- as.data.frame(do.call(rbind, unname(train)))
        norm <- normalize_split(list(train = full_train,
                                     test  = test,
                                     secret_test = secret_test),
                                     target = target)
        
        best_params <- tune_res$best_params
        fit <- do.call(model$train, c(list(train = norm$train, target = target), best_params))
        
        test_preds   <- model$predict(fit, norm$test, target)
        test_score   <- scoring(pred_probs = test_preds, true_labels = test[[target]])
        secret_preds <- model$predict(fit, norm$secret_test, target)
        secret_score <- scoring(pred_probs = secret_preds, true_labels = secret_test[[target]])
        
        task_model_results[[length(task_model_results) + 1]] <- data.frame(
          splitter_type = split_name,
          repeat_idx    = rep_idx,
          fold_idx      = k,
          model_type    = model_name,
          test_perf     = test_score,
          secret_perf   = secret_score,
          tuning_perf   = tune_res$best_performance$mean_score,
          tuning_sd     = tune_res$best_performance$sd_score,
          params_used   = paste(names(best_params), best_params, sep = ":", collapse = ", ")
        )
      }
    }
    
    do.call(rbind, task_model_results)
  }, mc.cores = cores)#
  
  final_table <- do.call(rbind, all_results)
  rownames(final_table) <- NULL
  final_table
}
