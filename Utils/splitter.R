library(opdisDownsampling)
library(twinning)
library(parallel)
library(kohonen)

# Random Splitting
split_random <- function(data, target, seed, size = 0.8, ...) {
  check_target_column(data,target)
  
  set.seed(seed)
  
  n <- nrow(data)
  idx <- sample(seq_len(n), size = floor(size * n))
  
  train <- data[idx, , drop = FALSE]
  test <- data[-idx, , drop = FALSE]
  
  return(list(train = train, validation = NULL, test = test))
}

split_random_with_val <- function(
    data, target, seed,
    train_size, val_size, test_size, ...
) {
  check_target_column(data, target)
  stopifnot(abs(train_size + val_size + test_size - 1) < 1e-6)
  
  set.seed(seed)
  n <- nrow(data)
  idx <- sample(seq_len(n))
  
  n_train <- round(train_size * n)
  n_val   <- round(val_size * n)
  
  # Ensure everything adds up to n
  n_test <- n - n_train - n_val
  
  train_idx <- idx[seq_len(n_train)]
  val_idx   <- idx[(n_train + 1):(n_train + n_val)]
  test_idx  <- idx[(n_train + n_val + 1):n]
  
  train <- data[train_idx, , drop = FALSE]
  validation <- data[val_idx, , drop = FALSE]
  test <- data[test_idx, , drop = FALSE]
  
  return(list(train = train, validation = validation, test = test))
}

# Stratified Splitting 
split_stratified <- function(data, target, seed, size = 0.8, ...) {
  check_target_column(data, target)
  
  set.seed(seed)
  
  n <- nrow(data)
  y <- data[[target]]
  
  all_indices <- seq_len(n)
  
  # Split row indices into groups based on class in y
  # Example: list(A = [1,4,7], B = [2,3,5], ...)
  class_indices <- split(all_indices, y)
  

  train_indices <- c()
  # Loop over each class
  for (class_name in names(class_indices)) {
    
    indices_for_class <- class_indices[[class_name]]
    
    n_class <- length(indices_for_class)
    
    n_train_class <- floor(size * n_class)
    
    # Sample indices for training (from this class only)
    sampled_indices <- sample(indices_for_class, n_train_class)
    
    train_indices <- c(train_indices, sampled_indices)
  }
  
  train <- data[train_indices, , drop = FALSE]
  
  test_indices <- setdiff(all_indices, train_indices)
  test <- data[test_indices, , drop = FALSE]
  
  return(list(train = train, validation = NULL, test = test))
}

split_stratified_with_val <- function(
    data, target, seed,
    train_size, val_size, test_size, ...
) {
  check_target_column(data, target)
  
  set.seed(seed)
  
  n <- nrow(data)
  y <- data[[target]]
  
  all_indices <- seq_len(n)
  
  # Split row indices into groups based on class in y
  class_indices <- split(all_indices, y)
  
  train_indices <- c()
  val_indices   <- c()
  test_indices  <- c()
  
  # Loop over each class
  for (class_name in names(class_indices)) {
    indices_for_class <- class_indices[[class_name]]
    n_class <- length(indices_for_class)
    
    # Shuffle indices for this class
    indices_for_class <- sample(indices_for_class)
    
    # Numbers for this class
    n_train_class <- floor(train_size * n_class)
    n_val_class   <- floor(val_size * n_class)
    n_test_class  <- n_class - n_train_class - n_val_class

    # Slice
    train_idx_class <- indices_for_class[1:n_train_class]
    val_idx_class   <- indices_for_class[(n_train_class + 1):(n_train_class + n_val_class)]
    test_idx_class  <- indices_for_class[(n_train_class + n_val_class + 1):n_class]
    
    # Collect
    train_indices <- c(train_indices, train_idx_class)
    val_indices   <- c(val_indices, val_idx_class)
    test_indices  <- c(test_indices, test_idx_class)
  }
  
  # Build datasets
  train <- data[train_indices, , drop = FALSE]
  validation <- data[val_indices, , drop = FALSE]
  test <- data[test_indices, , drop = FALSE]
  
  return(list(train = train, validation = validation, test = test))
}

# central wrapper for opdis library
downsample <- function(Data, Cls = NULL, Size, Seed, nTrials, MaxCores) {
  args <- list(
    Data         = Data,
    Size         = Size,
    Seed         = Seed,
    nTrials      = nTrials,
    MaxCores     = MaxCores,
    CheckRemoved = TRUE
  )
  # Class labels only for classification (factor/character target).
  # Cls must be left out entirely rather than set to NULL: opdisDownsampling
  # checks missing(Cls), and Cls = NULL would fail its length check.
  if (!is.null(Cls) && (is.factor(Cls) || is.character(Cls))) {
    args$Cls <- Cls
  }
  do.call(opdisDownsampling, args)
}

# General Opdis splitter function
split_opdis <- function(data, target, seed, size = 0.8, nTrials = 1000, ...) {
  check_target_column(data, target)
  
  X_temp <- data[, setdiff(names(data), target), drop = FALSE]
  y_temp <- data[[target]]
  
  ds_result <- downsample(
    Data = X_temp,
    Cls = y_temp,
    Size = size,
    Seed = seed,
    nTrials = nTrials,
    MaxCores = parallel::detectCores() - 1
  )
  
  train_idx <- ds_result$ReducedInstances
  test_idx <- ds_result$RemovedInstances
  
  train <- data[train_idx, , drop = FALSE]
  test  <- data[test_idx, , drop = FALSE]
  
  return(list(train = train, validation = NULL, test = test))
}


sbss_two_way <- function(data, target, seed, size, use_target, verbose = FALSE) {
  check_target_column(data, target)
  if (size <= 0 || size >= 1) stop("size must be between 0 and 1.")
  
  set.seed(seed)
  n <- nrow(data)
  X <- if (use_target) {
    as.matrix(data) # predictors + target
  } else {
    as.matrix(data[, setdiff(names(data), target), drop = FALSE]) # predictors only
  }
  
  # Map size: k = beta * n^0.54, r/c = gamma
  beta  <- 1
  # ratio of SOM grid
  gamma <- 1.6
  k <- beta * n^0.54
  som_rows <- max(round(sqrt(gamma * k)), 2)
  som_cols <- max(round(som_rows / gamma), 2)
  
  # SOM training: two-phase schedule from May et al. (2010), Table 2
  grid <- kohonen::somgrid(xdim = som_cols, ydim = som_rows,
                           topo = "rectangular",
                           neighbourhood.fct = "gaussian")
  
  # Phase 1: ordering
  som_order <- kohonen::supersom(
    data = X, grid = grid, rlen = 2,
    alpha = c(0.9, 0.01), radius = som_rows, keep.data = FALSE
  )
  
  # Phase 2: tuning
  som_model <- kohonen::supersom(
    data = X, grid = grid, rlen = 20,
    alpha = c(0.01, 0), radius = 1,
    init = som_order$codes, keep.data = TRUE
  )
  
  note <- function(...) if (verbose) message(...)
  
  # STEP 1: describe each cluster (one row per non-empty SOM unit)
  cluster_id    <- som_model$unit.classif
  cluster_names <- sort(unique(cluster_id))
  
  clusters <- data.frame(cluster = cluster_names)
  clusters$size <- sapply(cluster_names, function(c) sum(cluster_id == c))
  
  note(sprintf("[SBSS-2way] SOM grid: %d x %d = %d units, %d used",
               som_rows, som_cols, som_rows * som_cols, nrow(clusters)))
  note(sprintf("[SBSS-2way] Cluster sizes: min = %d, median = %.0f, max = %d",
               min(clusters$size), median(clusters$size), max(clusters$size)))
  
  # STEP 2: proportional allocation of the training share per cluster
  #   n_h = N_h * size, rounded down; the remaining points go to the clusters
  #   with the largest decimal parts so the total is exactly floor(size * n)
  total   <- floor(size * n)
  quota   <- clusters$size * size
  whole   <- floor(quota)
  missing <- total - sum(whole)
  
  if (missing > 0) {
    decimals <- quota - whole
    decimals[whole >= clusters$size] <- -1   # full clusters cannot take more
    winners <- order(decimals, decreasing = TRUE)[seq_len(missing)]
    whole[winners] <- whole[winners] + 1
  } else if (missing < 0) {
    decimals <- quota - whole
    decimals[whole == 0] <- Inf              # clusters at 0 cannot give any back
    losers <- order(decimals)[seq_len(-missing)]
    whole[losers] <- whole[losers] - 1
  }
  
  clusters$n_train <- as.integer(whole)
  clusters$n_test  <- clusters$size - clusters$n_train
  
  note(sprintf("[SBSS-2way] allocated %d training points (target %d)",
               sum(clusters$n_train), total))
  
  # STEP 3: inside each cluster, shuffle rows and label them
  label <- character(n)
  for (i in seq_len(nrow(clusters))) {
    rows_here <- which(cluster_id == clusters$cluster[i])
    shuffled  <- rows_here[sample.int(length(rows_here))]
    label[shuffled] <- c(rep("train", clusters$n_train[i]),
                         rep("test",  clusters$n_test[i]))
  }
  
  list(train      = data[label == "train", , drop = FALSE],
       validation = NULL,
       test       = data[label == "test",  , drop = FALSE])
}

split_sbss <- function(data, target, seed, size = 0.7, verbose = FALSE, ...) {
  sbss_two_way(data, target, seed, size, use_target = TRUE, verbose = verbose)
}

split_sbss_no_target <- function(data, target, seed, size = 0.7, verbose = FALSE, ...) {
  sbss_two_way(data, target, seed, size, use_target = FALSE, verbose = verbose)
}

split_opdis_with_rand_test <- function(data, target, seed, 
                                      train_size, 
                                      val_size, 
                                      test_size, 
                                      nTrials = 1000, ...) {
  check_target_column(data, target)
  
  # Ensure sizes sum to 1
  total_size <- train_size + val_size + test_size
  if (abs(total_size - 1) > 1e-5) {
    stop("train_size, val_size, and test_size must sum to 1.")
  }
  
  n <- nrow(data)
  # --- Random Split for Test Set ---
  set.seed(seed)
  test_idx <- sample(seq_len(n), size = round(n * test_size), replace = FALSE)
  
  test_set <- data[test_idx, , drop = FALSE]
  
  # The remaining data pool for Train + Val
  train_val_idx <- setdiff(seq_len(n), test_idx)
  train_val_data <- data[train_val_idx, , drop = FALSE]

  # --- OPDIS Downsampling for Train vs Validation ---
  # Extract the target and features for the remaining pool
  X_pool <- train_val_data[, setdiff(names(data), target), drop = FALSE]
  y_pool <- train_val_data[[target]]
  
  # Calculate relative size: train_size / (train_size + val_size)
  relative_train_size <- train_size / (train_size + val_size)
  
  ds_result <- downsample(
    Data = X_pool,
    Cls = y_pool,
    Size = relative_train_size,
    Seed = seed,
    nTrials = nTrials,
    MaxCores = parallel::detectCores() - 1
  )
  
  # Get the row names that OPDIS selected for training
  train_names <- as.character(ds_result$ReducedInstances)
  
  # Get all row names available in the pool
  all_pool_names <- rownames(train_val_data)
  
  # Validation names are simply the ones in the pool NOT in training
  val_names <- setdiff(all_pool_names, train_names)
  
  # Final subsetting using the names
  train_set <- train_val_data[train_names, , drop = FALSE]
  val_set   <- train_val_data[val_names, , drop = FALSE]
  
  return(list(
    train = train_set, 
    validation = val_set, 
    test = test_set
  ))
}

split_opdis_with_double_val <- function(data, target, seed, 
                                       train_size, 
                                       val_size, 
                                       test_size, 
                                       nTrials = 1000, ...) {
  
  check_target_column(data, target)
  
  # Ensure sizes sum to 1 (or close enough)
  total_size <- train_size + val_size + test_size
  if (abs(total_size - 1) > 1e-5) {
    stop("train_size, val_size, and test_size must sum to 1.")
  }
  
  # Separate features and target
  X <- data[, setdiff(names(data), target), drop = FALSE]
  y <- data[[target]]
  
  # Separate Test set from (Train + Validation)
  # Size here is the proportion of the TOTAL data to keep for Train + Val
  combined_train_val_size <- train_size + val_size
  
  ds_result1 <- downsample(
    Data = X,
    Cls = y,
    Size = combined_train_val_size,
    Seed = seed,
    nTrials = nTrials,
    MaxCores = parallel::detectCores() - 1
  )
  
  # Indices for the combined (Train + Val) pool
  train_val_idx <- as.numeric(ds_result1$ReducedInstances)
  
  # Identify Test set (the remainder)
  test_idx <- as.numeric(ds_result1$RemovedInstances)
  test_set <- data[test_idx, , drop = FALSE]
  
  # Split the combined pool into Train and Validation
  # The 'Size' parameter in downsample is relative to the input Data.
  # So we need: train_size / (train_size + val_size)
  relative_train_size <- train_size / combined_train_val_size
  
  ds_result2 <- downsample(
    Data = X[train_val_idx, , drop = FALSE],
    Cls = y[train_val_idx],
    Size = relative_train_size,
    Seed = seed,
    nTrials = nTrials,
    MaxCores = parallel::detectCores() - 1
  )
  
  # Final Training indices
  # Extract them and ensure they map back to the original data.
  train_idx <- as.numeric(ds_result2$ReducedInstances)
  train_set <- data[train_idx, , drop = FALSE]
  
  # Validation set: everything in the combined pool that isn't in train
  val_idx <- as.numeric(ds_result2$RemovedInstances)
  val_set <- data[val_idx, , drop = FALSE]
  
  return(list(
    train = train_set,
    validation = val_set,
    test = test_set
  ))
}

split_twinning <- function(data, target, seed, size = 0.8) {
  check_target_column(data, target)
  
  # Total rows
  n <- nrow(data)
  
  # r must be integer
  r_val <- as.integer(round(1 / (1 - size)))
  
  # Handle reproducibility
  set.seed(seed)
  u1_val <- sample(seq_len(n), 1)
  
  # Convert character columns to factors, keep numeric as-is
  data[] <- lapply(data, function(col) {
    if (is.character(col)) {
      return(factor(col))
    } else {
      return(col)
    }
  })
  
  # Get smaller twin indices
  idx_small <- twinning::twin(
    data = data,
    r = r_val,
    u1 = u1_val,         # Behaves like seed
    format_data = TRUE
  )
  
  # Choose train/test depending on size
  if (length(idx_small) / n >= size) {
    train_idx <- idx_small
    test_idx  <- setdiff(seq_len(n), idx_small)
  } else {
    test_idx  <- idx_small
    train_idx <- setdiff(seq_len(n), idx_small)
  }
  
  # Recombine X and y
  train <- data[train_idx, , drop = FALSE]
  test  <- data[test_idx, , drop = FALSE]
  
  return(list(train = train, validation = NULL, test = test))
}

split_twinning_no_target <- function(data, target, seed, size = 0.8) {
  # Separate predictors (X) and target (y)
  predictors <- data[, setdiff(names(data), target), drop = FALSE]
  
  # Total number of rows
  n <- nrow(predictors)
  
  # Compute r parameter for twinning
  r_val <- as.integer(round(1 / (1 - size)))
  
  # Set random seed for reproducibility
  set.seed(seed)
  u1_val <- sample(seq_len(n), 1)
  
  # Convert character columns to factors (as twinning expects)
  predictors[] <- lapply(predictors, function(col) {
    if (is.character(col)) {
      return(factor(col))
    } else {
      return(col)
    }
  })
  
  # Run twinning *only* on predictors 
  idx_small <- twinning::twin(
    data = predictors,
    r = r_val,
    u1 = u1_val,
    format_data = TRUE
  )
  
  # Choose train/test depending on which is closer to requested size
  if (length(idx_small) / n >= size) {
    train_idx <- idx_small
    test_idx  <- setdiff(seq_len(n), idx_small)
  } else {
    test_idx  <- idx_small
    train_idx <- setdiff(seq_len(n), idx_small)
  }
  
  # Combine indices with original data (including target now)
  train <- data[train_idx, , drop = FALSE]
  test  <- data[test_idx, , drop = FALSE]
  
  # Return clean split
  return(list(
    train = train,
    validation = NULL,
    test = test
  ))
}

split_twinning_with_rand_test <- function(data, target, seed, 
                                         train_size, 
                                         val_size, 
                                         test_size) {
  check_target_column(data, target)
  
  # Ensure sizes sum to 1
  total_size <- train_size + val_size + test_size
  if (abs(total_size - 1) > 1e-5) {
    stop("train_size, val_size, and test_size must sum to 1.")
  }
  
  n <- nrow(data)
  
  # Convert character columns to factors (required for twinning)
  data[] <- lapply(data, function(col) if (is.character(col)) factor(col) else col)
  
  # ---  Random Split for Test Set ---
  set.seed(seed)
  test_indices <- sample(seq_len(n), size = round(n * test_size), replace = FALSE)
  
  test_set <- data[test_indices, , drop = FALSE]
  train_val_idx <- setdiff(seq_len(n), test_indices)
  train_val_data <- data[train_val_idx, , drop = FALSE]
  
  # --- Twinning for Train vs Validation ---
  # Calculate r for the Validation set relative to the remaining pool
  # r = 1 / (val_size / (train_size + val_size))
  relative_val_proportion <- val_size / (train_size + val_size)
  r_val <- as.integer(round(1 / relative_val_proportion))
  
  # New seed for twinning step
  set.seed(seed + 1L)
  u1_val <- sample(seq_along(train_val_idx), 1)
  
  # Twinning on the remaining data
  idx_small_twin <- twinning::twin(
    data = train_val_data, 
    r = r_val, 
    u1 = u1_val, 
    format_data = TRUE
  )
  
  # Assign the 'twin' to validation and the rest to training
  # (idx_small_twin is relative to the train_val_data subset)
  val_indices <- train_val_idx[idx_small_twin]
  train_indices <- setdiff(train_val_idx, val_indices)
  
  return(list(
    train = data[train_indices, , drop = FALSE],
    validation = data[val_indices, , drop = FALSE],
    test = test_set
  ))
}

split_twinning_with_double_val <- function(data, target, seed, 
                                           train_size, 
                                           val_size, 
                                           test_size) {
  check_target_column(data, target)
  # Check sums
  total_size <- train_size + val_size + test_size
  if (abs(total_size - 1) > 1e-5) {
    stop("train_size, val_size, and test_size must sum to 1.")
  }
  
  n <- nrow(data)
  
  # Convert character columns to factors (required for twinning)
  data[] <- lapply(data, function(col) {
    if (is.character(col)) factor(col) else col
  })
  
  # --- Split into (Train + Val) vs Test ---
  # Twinning takes a set and splits it into r groups.
  r_val1 <- as.integer(round(1 / test_size))
  
  set.seed(seed)
  u1_val1 <- sample(seq_len(n), 1)
  
  idx_small1 <- twinning::twin(
    data = data,
    r = r_val1,
    u1 = u1_val1,
    format_data = TRUE
  )
  
  # Designate the 'small' twin as the test set
  test_idx <- idx_small1
  train_val_idx <- setdiff(seq_len(n), test_idx)
  
  # --- Split (Train + Val) into Train vs Val ---
  # Need the proportion of Validation relative to the remaining pool
  # relative_val_size = val_size / (train_size + val_size)
  combined_pool_size <- train_size + val_size
  relative_val_size <- val_size / combined_pool_size
  
  r_val2 <- as.integer(round(1 / relative_val_size))
  
  set.seed(seed + 1L)
  u1_val2 <- sample(seq_along(train_val_idx), 1)
  
  idx_small2 <- twinning::twin(
    data = data[train_val_idx, , drop = FALSE],
    r = r_val2,
    u1 = u1_val2,
    format_data = TRUE
  )
  
  # Map indices back to the original data frame
  val_idx <- train_val_idx[idx_small2]
  final_train_idx <- setdiff(train_val_idx, val_idx)
  
  # Create data frames
  return(list(
    train = data[final_train_idx, , drop = FALSE],
    validation = data[val_idx, , drop = FALSE],
    test = data[test_idx, , drop = FALSE]
  ))
}


split_twinning_no_target_with_val <- function(data, target, seed,
                                              train_size,
                                              val_size,
                                              test_size) {
  check_target_column(data, target)
  
  total_size <- train_size + val_size + test_size
  if (abs(total_size - 1) > 1e-5) {
    stop("train_size, val_size, and test_size must sum to 1.")
  }
  
  n <- nrow(data)
  
  # Predictors only 
  predictors <- data[, setdiff(names(data), target), drop = FALSE]
  
  # Convert character columns to factors
  predictors[] <- lapply(predictors, function(col) {
    if (is.character(col)) factor(col) else col
  })
  
  # --- Step 1: Split into (Train + Val) vs Test ---
  r_val1 <- as.integer(round(1 / test_size))
  
  set.seed(seed)
  u1_val1 <- sample(seq_len(n), 1)
  
  idx_small1 <- twinning::twin(
    data = predictors,
    r = r_val1,
    u1 = u1_val1,
    format_data = TRUE
  )
  
  test_idx      <- idx_small1
  train_val_idx <- setdiff(seq_len(n), test_idx)
  
  # --- Step 2: Split (Train + Val) into Train vs Val ---
  relative_val_size <- val_size / (train_size + val_size)
  r_val2 <- as.integer(round(1 / relative_val_size))
  
  set.seed(seed + 1L)
  u1_val2 <- sample(seq_along(train_val_idx), 1)
  
  idx_small2 <- twinning::twin(
    data = predictors[train_val_idx, , drop = FALSE],  # predictors only, no target
    r = r_val2,
    u1 = u1_val2,
    format_data = TRUE
  )
  
  # Map indices back to original
  val_idx         <- train_val_idx[idx_small2]
  final_train_idx <- setdiff(train_val_idx, val_idx)
  
  return(list(
    train      = data[final_train_idx, , drop = FALSE],
    validation = data[val_idx,         , drop = FALSE],
    test       = data[test_idx,         , drop = FALSE]
  ))
}

split_sbss_proportional_no_target <- function(data, target, seed,
                                    train_size, val_size, test_size,
                                    verbose = FALSE) {
  check_target_column(data, target)
  if (abs(train_size + val_size + test_size - 1) > 1e-5)
    stop("train_size, val_size, and test_size must sum to 1.")
  
  set.seed(seed)
  n <- nrow(data)
  X <- as.matrix(data[, setdiff(names(data), target), drop = FALSE])
  
  # Map size: k = beta * n^0.54, r/c = gamma
  beta <- 1
  # ratio of SOM grid
  gamma <- 1.6 
  k <- beta * n^0.54
  som_rows <- max(round(sqrt(gamma * k)), 2)
  som_cols <- max(round(som_rows / gamma), 2)
  
  # SOM training: two-phase schedule from May et al. (2010), Table 2
  grid <- kohonen::somgrid(xdim = som_cols, ydim = som_rows,
                           topo = "rectangular",
                           neighbourhood.fct = "gaussian")
  
  # Phase 1: ordering
  som_order <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 2,
    alpha  = c(0.9, 0.01),
    radius = som_rows,
    keep.data = FALSE
  )
  
  # Phase 2: tuning
  som_model <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 20,
    alpha  = c(0.01, 0),
    radius = 1,
    init   = som_order$codes,
    keep.data = TRUE
  )
  
  note <- function(...) if (verbose) message(...)
  
  # STEP 1: Describe each cluster (one row per cluster)
  cluster_id    <- som_model$unit.classif
  cluster_names <- sort(unique(cluster_id))
  
  clusters <- data.frame(cluster = cluster_names)
  clusters$size <- sapply(cluster_names, function(c) sum(cluster_id == c))
  
  # ---- DIAGNOSTIC: SOM size, empty units, tiny clusters ----
  n_units <- som_rows * som_cols
  singles <- clusters$cluster[clusters$size == 1]
  tiny    <- clusters$cluster[clusters$size == 2]
  
  note(sprintf("[SBSS-P] SOM grid: %d x %d = %d units, %d used, %d empty",
               som_rows, som_cols, n_units, nrow(clusters), n_units - nrow(clusters)))
  note(sprintf("[SBSS-P] Cluster sizes: min = %d, median = %.0f, max = %d",
               min(clusters$size), median(clusters$size), max(clusters$size)))
  if (length(singles) > 0)
    note(sprintf("[SBSS-P] WARNING: %d single-point cluster(s) (units: %s).",
                 length(singles), paste(singles, collapse = ", ")))
  if (length(tiny) > 0)
    note(sprintf("[SBSS-P] NOTE: %d cluster(s) with only 2 points (units: %s).",
                 length(tiny), paste(tiny, collapse = ", ")))
  
  # STEP 2: Proportional allocation
  # Every cluster gives the same fraction of its points to each set:
  #   n_h = N_h * (set size / n)
  clusters$n_train <- 0L
  clusters$n_val   <- 0L
  
  targets   <- c(n_train = floor(train_size * n),
                 n_val   = floor(val_size * n))
  fractions <- c(n_train = train_size, n_val = val_size)
  
  for (column in names(targets)) {
    total    <- targets[[column]]
    capacity <- clusters$size - clusters$n_train - clusters$n_val  # points still unassigned
    
    # Ideal (fractional) quota per cluster
    quota <- clusters$size * fractions[[column]]
    quota <- pmin(quota, capacity)
    
    # Round down, then give the missing points to the clusters
    # with the largest decimal parts so the total is exact.
    whole   <- floor(quota)
    missing <- total - sum(whole)
    
    if (missing > 0) {
      decimals <- quota - whole
      decimals[whole >= capacity] <- -1     # full clusters can't take more
      winners <- order(decimals, decreasing = TRUE)[seq_len(missing)]
      whole[winners] <- whole[winners] + 1
    } else if (missing < 0) {
      # Can happen if floor(size * fraction) summed above the target: remove extras
      decimals <- quota - whole
      decimals[whole == 0] <- Inf           # clusters at 0 can't give any back
      losers <- order(decimals)[seq_len(-missing)]
      whole[losers] <- whole[losers] - 1
    }
    
    clusters[[column]] <- as.integer(whole)
    note(sprintf("[SBSS-P] (%s) allocated %d points (target %d)",
                 column, sum(clusters[[column]]), total))
  }
  
  clusters$n_test <- clusters$size - clusters$n_train - clusters$n_val
  
  # ---- DIAGNOSTIC: clusters missing from a set ----
  note(sprintf("[SBSS-P] Clusters with no TRAIN point: %d | no VALIDATION point: %d | no TEST point: %d (of %d)",
               sum(clusters$n_train == 0), sum(clusters$n_val == 0),
               sum(clusters$n_test == 0), nrow(clusters)))
  
  # STEP 3: Inside each cluster, shuffle rows and label them
  label <- character(n)
  
  for (i in seq_len(nrow(clusters))) {
    rows_here <- which(cluster_id == clusters$cluster[i])
    shuffled  <- rows_here[sample.int(length(rows_here))]
    
    label[shuffled] <- c(rep("train",      clusters$n_train[i]),
                         rep("validation", clusters$n_val[i]),
                         rep("test",       clusters$n_test[i]))
  }
  
  list(train      = data[label == "train", , drop = FALSE],
       validation = data[label == "validation", , drop = FALSE],
       test       = data[label == "test", , drop = FALSE])
}

split_sbss_proportional <- function(data, target, seed,
                                              train_size, val_size, test_size,
                                              verbose = FALSE) {
  check_target_column(data, target)
  if (abs(train_size + val_size + test_size - 1) > 1e-5)
    stop("train_size, val_size, and test_size must sum to 1.")
  
  set.seed(seed)
  n <- nrow(data)
  X <- as.matrix(data)
  
  # Map size: k = beta * n^0.54, r/c = gamma
  beta <- 1
  gamma <- 1.6 # ratio of SOM grid
  k <- beta * n^0.54
  som_rows <- max(round(sqrt(gamma * k)), 2)
  som_cols <- max(round(som_rows / gamma), 2)
  
  # SOM training: two-phase schedule from May et al. (2010), Table 2
  grid <- kohonen::somgrid(xdim = som_cols, ydim = som_rows,
                           topo = "rectangular",
                           neighbourhood.fct = "gaussian")
  
  # Phase 1: ordering
  som_order <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 2,
    alpha  = c(0.9, 0.01),
    radius = som_rows,
    keep.data = FALSE
  )
  
  # Phase 2: tuning
  som_model <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 20,
    alpha  = c(0.01, 0),
    radius = 1,
    init   = som_order$codes,
    keep.data = TRUE
  )
  
  note <- function(...) if (verbose) message(...)
  
  # STEP 1: Describe each cluster (one row per cluster)
  cluster_id    <- som_model$unit.classif
  cluster_names <- sort(unique(cluster_id))
  
  clusters <- data.frame(cluster = cluster_names)
  clusters$size <- sapply(cluster_names, function(c) sum(cluster_id == c))
  
  # ---- DIAGNOSTIC: SOM size, empty units, tiny clusters ----
  n_units <- som_rows * som_cols
  singles <- clusters$cluster[clusters$size == 1]
  tiny    <- clusters$cluster[clusters$size == 2]
  
  note(sprintf("[SBSS-P] SOM grid: %d x %d = %d units, %d used, %d empty",
               som_rows, som_cols, n_units, nrow(clusters), n_units - nrow(clusters)))
  note(sprintf("[SBSS-P] Cluster sizes: min = %d, median = %.0f, max = %d",
               min(clusters$size), median(clusters$size), max(clusters$size)))
  if (length(singles) > 0)
    note(sprintf("[SBSS-P] WARNING: %d single-point cluster(s) (units: %s).",
                 length(singles), paste(singles, collapse = ", ")))
  if (length(tiny) > 0)
    note(sprintf("[SBSS-P] NOTE: %d cluster(s) with only 2 points (units: %s).",
                 length(tiny), paste(tiny, collapse = ", ")))
  
  # STEP 2: Proportional allocation
  # Every cluster gives the same fraction of its points to each set:
  #   n_h = N_h * (set size / n)
  clusters$n_train <- 0L
  clusters$n_val   <- 0L
  
  targets   <- c(n_train = floor(train_size * n),
                 n_val   = floor(val_size * n))
  fractions <- c(n_train = train_size, n_val = val_size)
  
  for (column in names(targets)) {
    total    <- targets[[column]]
    capacity <- clusters$size - clusters$n_train - clusters$n_val  # points still unassigned
    
    # Ideal (fractional) quota per cluster
    quota <- clusters$size * fractions[[column]]
    quota <- pmin(quota, capacity)
    
    # Round down, then give the missing points to the clusters
    # with the largest decimal parts so the total is exact.
    whole   <- floor(quota)
    missing <- total - sum(whole)
    
    if (missing > 0) {
      decimals <- quota - whole
      decimals[whole >= capacity] <- -1     # full clusters can't take more
      winners <- order(decimals, decreasing = TRUE)[seq_len(missing)]
      whole[winners] <- whole[winners] + 1
    } else if (missing < 0) {
      # Can happen if floor(size * fraction) summed above the target: remove extras
      decimals <- quota - whole
      decimals[whole == 0] <- Inf           # clusters at 0 can't give any back
      losers <- order(decimals)[seq_len(-missing)]
      whole[losers] <- whole[losers] - 1
    }
    
    clusters[[column]] <- as.integer(whole)
    note(sprintf("[SBSS-P] (%s) allocated %d points (target %d)",
                 column, sum(clusters[[column]]), total))
  }
  
  clusters$n_test <- clusters$size - clusters$n_train - clusters$n_val
  
  # ---- DIAGNOSTIC: clusters missing from a set ----
  note(sprintf("[SBSS-P] Clusters with no TRAIN point: %d | no VALIDATION point: %d | no TEST point: %d (of %d)",
               sum(clusters$n_train == 0), sum(clusters$n_val == 0),
               sum(clusters$n_test == 0), nrow(clusters)))
  
  # STEP 3: Inside each cluster, shuffle rows and label them
  label <- character(n)
  
  for (i in seq_len(nrow(clusters))) {
    rows_here <- which(cluster_id == clusters$cluster[i])
    shuffled  <- rows_here[sample.int(length(rows_here))]
    
    label[shuffled] <- c(rep("train",      clusters$n_train[i]),
                         rep("validation", clusters$n_val[i]),
                         rep("test",       clusters$n_test[i]))
  }
  
  list(train      = data[label == "train", , drop = FALSE],
       validation = data[label == "validation", , drop = FALSE],
       test       = data[label == "test", , drop = FALSE])
}

split_sbss_proportional_random_test <- function(data, target, seed,
                                                train_size, val_size, test_size,
                                                verbose = FALSE) {
  check_target_column(data, target)
  if (abs(train_size + val_size + test_size - 1) > 1e-5)
    stop("train_size, val_size, and test_size must sum to 1.")
  
  set.seed(seed)
  n <- nrow(data)
  
  # Random test set (simple random sampling, before any clustering)
  n_test    <- round(test_size * n)
  test_rows <- sample.int(n, n_test)
  dev_rows  <- setdiff(seq_len(n), test_rows)   # rows used for train + validation
  n_dev     <- length(dev_rows)
  
  # SOM input: inputs AND target, development rows only (no test data involved)
  X <- as.matrix(data[dev_rows, , drop = FALSE])
  
  # Map size is based on the development set size
  beta <- 1
  gamma <- 1.6
  k <- beta * n_dev^0.54
  som_rows <- max(round(sqrt(gamma * k)), 2)
  som_cols <- max(round(som_rows / gamma), 2)
  
  grid <- kohonen::somgrid(xdim = som_cols, ydim = som_rows,
                           topo = "rectangular",
                           neighbourhood.fct = "gaussian")
  
  # Phase 1: ordering
  som_order <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 2,
    alpha  = c(0.9, 0.01),
    radius = som_rows,
    keep.data = FALSE
  )
  
  # Phase 2: tuning
  som_model <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 20,
    alpha  = c(0.01, 0),
    radius = 1,
    init   = som_order$codes,
    keep.data = TRUE
  )
  
  note <- function(...) if (verbose) message(...)
  
  # Describe each cluster (one row per cluster)
  # cluster_id[j] is the cluster of data[dev_rows[j], ]
  cluster_id    <- som_model$unit.classif
  cluster_names <- sort(unique(cluster_id))
  
  clusters <- data.frame(cluster = cluster_names)
  clusters$size <- sapply(cluster_names, function(c) sum(cluster_id == c))
  
  n_units <- som_rows * som_cols
  singles <- clusters$cluster[clusters$size == 1]
  
  note(sprintf("[SBSS-P] Random test set: %d rows. Development set: %d rows.",
               n_test, n_dev))
  note(sprintf("[SBSS-P] SOM grid: %d x %d = %d units, %d used, %d empty",
               som_rows, som_cols, n_units, nrow(clusters), n_units - nrow(clusters)))
  note(sprintf("[SBSS-P] Cluster sizes: min = %d, median = %.0f, max = %d",
               min(clusters$size), median(clusters$size), max(clusters$size)))
  if (length(singles) > 0)
    note(sprintf("[SBSS-P] WARNING: %d single-point cluster(s) (units: %s).",
                 length(singles), paste(singles, collapse = ", ")))
  
  # Proportional allocation of the development set into train / validation
  # Every cluster gives the same fraction of its points to training:
  #   n_h = N_h * (n_train / n_dev). The rest of the cluster is validation.
  n_train <- floor(train_size * n)
  n_train <- min(n_train, n_dev)
  
  quota <- clusters$size * n_train / n_dev        # fractional quota per cluster
  whole <- floor(quota)
  
  # Hand the missing points to the clusters with the largest decimal parts
  missing <- n_train - sum(whole)
  if (missing > 0) {
    decimals <- quota - whole
    winners  <- order(decimals, decreasing = TRUE)[seq_len(missing)]
    whole[winners] <- whole[winners] + 1
  }
  
  clusters$n_train <- as.integer(whole)
  clusters$n_val   <- clusters$size - clusters$n_train
  
  note(sprintf("[SBSS-P] Train: %d points (target %d), validation: %d points",
               sum(clusters$n_train), n_train, sum(clusters$n_val)))
  note(sprintf("[SBSS-P] Clusters with no TRAIN point: %d | no VALIDATION point: %d (of %d)",
               sum(clusters$n_train == 0), sum(clusters$n_val == 0), nrow(clusters)))
  
  # Inside each cluster, shuffle rows and label them
  label <- character(n)
  label[test_rows] <- "test"
  
  for (i in seq_len(nrow(clusters))) {
    positions <- which(cluster_id == clusters$cluster[i])   # positions within dev_rows
    shuffled  <- positions[sample.int(length(positions))]
    
    label[dev_rows[shuffled]] <- c(rep("train",      clusters$n_train[i]),
                                   rep("validation", clusters$n_val[i]))
  }
  
  note(sprintf("[SBSS-P] Final sizes: train = %d, validation = %d, test = %d",
               sum(label == "train"), sum(label == "validation"), sum(label == "test")))
  
  list(train      = data[label == "train", , drop = FALSE],
       validation = data[label == "validation", , drop = FALSE],
       test       = data[label == "test", , drop = FALSE])
}

# Cross Validation Splitter--------------------------------------------------------
cv_split_random <- function(data, target, seed, k_folds, ...) {
  check_target_column(data, target)
  
  set.seed(seed)
  n <- nrow(data)
  idx <- sample(seq_len(n))
  
  fold_assignments <- cut(seq_len(n), breaks = k_folds, labels = FALSE)
  
  folds <- vector("list", k_folds)
  names(folds) <- paste0("fold_", seq_len(k_folds))
  
  for (k in seq_len(k_folds)) {
    folds[[k]] <- data[idx[fold_assignments == k], , drop = FALSE]
  }
  
  return(folds)
}

cv_split_stratified <- function(data, target, seed, k_folds, ...) {
  check_target_column(data, target)
  
  set.seed(seed)
  
  n <- nrow(data)
  y <- data[[target]]
  
  all_indices   <- seq_len(n)
  class_indices <- split(all_indices, y)
  
  # Assign fold indices per class to maintain class balance across folds
  fold_assignments <- integer(n)
  
  for (class_name in names(class_indices)) {
    indices_for_class <- class_indices[[class_name]]
    n_class           <- length(indices_for_class)
    
    # Shuffle within class
    indices_for_class <- sample(indices_for_class)
    
    # Assign folds round-robin within this class
    folds_for_class <- ((seq_len(n_class) - 1) %% k_folds) + 1
    fold_assignments[indices_for_class] <- folds_for_class
  }
  
  # Build fold subsets
  folds <- vector("list", k_folds)
  names(folds) <- paste0("fold_", seq_len(k_folds))
  
  for (k in seq_len(k_folds)) {
    folds[[k]] <- data[fold_assignments == k, , drop = FALSE]
  }
  
  return(folds)
}

cv_split_twinning <- function(data, target, seed, k_folds, ...) {
  check_target_column(data, target)
  
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  # Convert character columns to factors (required for twinning)
  data[] <- lapply(data, function(col) {
    if (is.character(col)) factor(col) else col
  })
  
  # Start with full dataset in queue
  queue <- list(data)
  split_counter <- 0L
  
  # Keep splitting until we have k_folds chunks
  while (length(queue) < k_folds) {
    next_queue <- list()
    
    for (chunk in queue) {
      split_counter <- split_counter + 1L
      current_seed  <- seed + split_counter
      
      set.seed(current_seed)
      u1 <- sample(seq_len(nrow(chunk)), 1)
      
      small_idx <- twinning::twin(
        data        = chunk,
        r           = 2L,
        u1          = u1,
        format_data = TRUE
      )
      
      large_idx <- setdiff(seq_len(nrow(chunk)), small_idx)
      
      next_queue <- c(next_queue, list(chunk[small_idx, , drop = FALSE],
                                       chunk[large_idx, , drop = FALSE]))
    }
    
    queue <- next_queue
  }
  
  folds <- setNames(queue, paste0("fold_", seq_len(k_folds)))
  return(folds)
}

cv_split_twinning_no_target <- function(data, target, seed, k_folds, ...) {
  check_target_column(data, target)
  
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  # Convert character columns to factors (required for twinning)
  data[] <- lapply(data, function(col) {
    if (is.character(col)) factor(col) else col
  })
  
  # Predictors only — no target leakage into twinning
  predictors <- data[, setdiff(names(data), target), drop = FALSE]
  
  # Start with full dataset indices in queue
  # Each queue element is a list of (predictor_rows, original_indices)
  queue <- list(list(preds = predictors, idx = seq_len(nrow(data))))
  split_counter <- 0L
  
  while (length(queue) < k_folds) {
    next_queue <- list()
    
    for (chunk in queue) {
      split_counter <- split_counter + 1L
      current_seed  <- seed + split_counter
      
      set.seed(current_seed)
      u1 <- sample(seq_len(nrow(chunk$preds)), 1)
      
      small_idx <- twinning::twin(
        data        = chunk$preds,
        r           = 2L,
        u1          = u1,
        format_data = TRUE
      )
      
      large_idx <- setdiff(seq_len(nrow(chunk$preds)), small_idx)
      
      next_queue <- c(next_queue, list(
        list(preds = chunk$preds[small_idx, , drop = FALSE],
             idx   = chunk$idx[small_idx]),
        list(preds = chunk$preds[large_idx, , drop = FALSE],
             idx   = chunk$idx[large_idx])
      ))
    }
    
    queue <- next_queue
  }
  
  # Reconstruct full data (with target) for each fold using tracked indices
  folds <- setNames(
    lapply(queue, function(chunk) data[chunk$idx, , drop = FALSE]),
    paste0("fold_", seq_len(k_folds))
  )
  
  return(folds)
}

cv_split_opdis <- function(data, target, seed, k_folds, nTrials = 1000, ...) {
  check_target_column(data, target)
  
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  X <- data[, setdiff(names(data), target), drop = FALSE]
  y <- data[[target]]
  
  # Convert character columns to factors
  data[] <- lapply(data, function(col) {
    if (is.character(col)) factor(col) else col
  })
  
  queue         <- list(data)
  split_counter <- 0L
  
  while (length(queue) < k_folds) {
    next_queue <- list()
    
    for (chunk in queue) {
      split_counter <- split_counter + 1L
      
      # Save chunk rownames, then reset for positional indexing
      chunk_rownames <- rownames(chunk)
      rownames(chunk) <- seq_len(nrow(chunk))
      
      X_chunk <- chunk[, setdiff(names(chunk), target), drop = FALSE]
      y_chunk <- chunk[[target]]
      
      ds_result <- downsample(
        Data     = X_chunk,
        Cls      = y_chunk,
        Size     = 0.5,
        Seed     = seed + split_counter + 1000,
        nTrials  = nTrials,
        MaxCores = parallel::detectCores() - 1
      )
      
      small_idx <- as.numeric(ds_result$RemovedInstances)
      large_idx <- setdiff(seq_len(nrow(chunk)), small_idx)
      
      small_chunk <- chunk[small_idx, , drop = FALSE]
      large_chunk <- chunk[large_idx, , drop = FALSE]
      
      # Restore original rownames on each piece
      rownames(small_chunk) <- chunk_rownames[small_idx]
      rownames(large_chunk) <- chunk_rownames[large_idx]
      
      next_queue <- c(next_queue, list(small_chunk, large_chunk))
    }
    queue <- next_queue
  }
  
  folds <- setNames(queue, paste0("fold_", seq_len(k_folds)))
  
  return(folds)
}

cv_split_sbss_proportional <- function(data, target, seed, k_folds,
                                       verbose = FALSE, ...) {
  check_target_column(data, target)
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  set.seed(seed)
  n <- nrow(data)
  
  # SOM input: inputs AND target
  X <- as.matrix(data)
  
  # Map size: k = beta * n^0.54, r/c = gamma
  beta <- 1
  gamma <- 1.6
  k <- beta * n^0.54
  som_rows <- max(round(sqrt(gamma * k)), 2)
  som_cols <- max(round(som_rows / gamma), 2)
  
  grid <- kohonen::somgrid(xdim = som_cols, ydim = som_rows,
                           topo = "rectangular",
                           neighbourhood.fct = "gaussian")
  
  # Phase 1: ordering
  som_order <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 2,
    alpha  = c(0.9, 0.01),
    radius = som_rows,
    keep.data = FALSE
  )
  
  # Phase 2: tuning
  som_model <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 20,
    alpha  = c(0.01, 0),
    radius = 1,
    init   = som_order$codes,
    keep.data = TRUE
  )
  
  note <- function(...) if (verbose) message(...)
  
  # Which cluster is every row in?
  cluster_id    <- som_model$unit.classif
  cluster_names <- sort(unique(cluster_id))
  cluster_size  <- table(cluster_id)
  
  note(sprintf("[SBSS-CV] SOM grid: %d x %d = %d units, %d used, %d empty",
               som_rows, som_cols, som_rows * som_cols,
               length(cluster_names), som_rows * som_cols - length(cluster_names)))
  note(sprintf("[SBSS-CV] Cluster sizes: min = %d, median = %.0f, max = %d",
               min(cluster_size), median(cluster_size), max(cluster_size)))
  if (any(cluster_size == 1))
    note(sprintf("[SBSS-CV] WARNING: %d single-point cluster(s).",
                 sum(cluster_size == 1)))
  if (any(cluster_size < k_folds))
    note(sprintf("[SBSS-CV] NOTE: %d cluster(s) have fewer points than k_folds (%d), so they are missing from some folds.",
                 sum(cluster_size < k_folds), k_folds))
  
  # Deal the rows of each cluster into folds
  # Shuffle the rows inside a cluster, then hand them out one by one to
  # fold 1, 2, ..., k, 1, 2, ... This is proportional allocation: every fold
  # gets (almost) the same number of points from every cluster.
  # The counter keeps running across clusters, so the leftover points of
  # different clusters go to different folds and fold sizes stay balanced.
  fold_of_row <- integer(n)
  counter <- 0
  
  for (cl in cluster_names) {
    rows_here <- which(cluster_id == cl)
    shuffled  <- rows_here[sample.int(length(rows_here))]
    
    fold_of_row[shuffled] <- (counter + seq_along(shuffled) - 1) %% k_folds + 1
    counter <- counter + length(shuffled)
  }
  
  # Collect the folds
  folds <- vector("list", k_folds)
  names(folds) <- paste0("fold_", seq_len(k_folds))
  
  for (f in seq_len(k_folds)) {
    folds[[f]] <- data[fold_of_row == f, , drop = FALSE]
  }
  
  note(sprintf("[SBSS-CV] Fold sizes: %s",
               paste(vapply(folds, nrow, integer(1)), collapse = ", ")))
  
  return(folds)
}

cv_split_sbss_proportional_no_target <- function(data, target, seed, k_folds,
                                       verbose = FALSE, ...) {
  check_target_column(data, target)
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  set.seed(seed)
  n <- nrow(data)
  
  # SOM input: inputs AND target
  X <-  X <- as.matrix(data[, setdiff(names(data), target), drop = FALSE])
    
  # Map size: k = beta * n^0.54, r/c = gamma
  beta <- 1
  gamma <- 1.6
  k <- beta * n^0.54
  som_rows <- max(round(sqrt(gamma * k)), 2)
  som_cols <- max(round(som_rows / gamma), 2)
  
  grid <- kohonen::somgrid(xdim = som_cols, ydim = som_rows,
                           topo = "rectangular",
                           neighbourhood.fct = "gaussian")
  
  # Phase 1: ordering
  som_order <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 2,
    alpha  = c(0.9, 0.01),
    radius = som_rows,
    keep.data = FALSE
  )
  
  # Phase 2: tuning
  som_model <- kohonen::supersom(
    data   = X,
    grid   = grid,
    rlen   = 20,
    alpha  = c(0.01, 0),
    radius = 1,
    init   = som_order$codes,
    keep.data = TRUE
  )
  
  note <- function(...) if (verbose) message(...)
  
  # Which cluster is every row in?
  cluster_id    <- som_model$unit.classif
  cluster_names <- sort(unique(cluster_id))
  cluster_size  <- table(cluster_id)
  
  note(sprintf("[SBSS-CV] SOM grid: %d x %d = %d units, %d used, %d empty",
               som_rows, som_cols, som_rows * som_cols,
               length(cluster_names), som_rows * som_cols - length(cluster_names)))
  note(sprintf("[SBSS-CV] Cluster sizes: min = %d, median = %.0f, max = %d",
               min(cluster_size), median(cluster_size), max(cluster_size)))
  if (any(cluster_size == 1))
    note(sprintf("[SBSS-CV] WARNING: %d single-point cluster(s).",
                 sum(cluster_size == 1)))
  if (any(cluster_size < k_folds))
    note(sprintf("[SBSS-CV] NOTE: %d cluster(s) have fewer points than k_folds (%d), so they are missing from some folds.",
                 sum(cluster_size < k_folds), k_folds))
  
  # Deal the rows of each cluster into folds
  # Shuffle the rows inside a cluster, then hand them out one by one to
  # fold 1, 2, ..., k, 1, 2, ... This is proportional allocation: every fold
  # gets (almost) the same number of points from every cluster.
  # The counter keeps running across clusters, so the leftover points of
  # different clusters go to different folds and fold sizes stay balanced.
  fold_of_row <- integer(n)
  counter <- 0
  
  for (cl in cluster_names) {
    rows_here <- which(cluster_id == cl)
    shuffled  <- rows_here[sample.int(length(rows_here))]
    
    fold_of_row[shuffled] <- (counter + seq_along(shuffled) - 1) %% k_folds + 1
    counter <- counter + length(shuffled)
  }
  
  # Collect the folds
  folds <- vector("list", k_folds)
  names(folds) <- paste0("fold_", seq_len(k_folds))
  
  for (f in seq_len(k_folds)) {
    folds[[f]] <- data[fold_of_row == f, , drop = FALSE]
  }
  
  note(sprintf("[SBSS-CV] Fold sizes: %s",
               paste(vapply(folds, nrow, integer(1)), collapse = ", ")))
  
  return(folds)
}


cv_split_dps <- function(data, target, seed, k_folds, ...) {
  check_target_column(data, target)
  
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  levels <- log2(k_folds)
  
  X <- data[, setdiff(names(data), target), drop = FALSE]
  
  if (is.factor(data[[target]])) {
    # classification: use given labs param by dps
    labs <- as.integer(data[[target]])
    result <- dps(A = as.matrix(X), levels = levels, labs = labs)
  } else {
    # regression: target enters the distance calculation
    result <- dps(A = cbind(as.matrix(X), y = data[[target]]),
                  levels = levels, labs = NULL)
  }
  
  fold_assignments <- result$R
  
  folds <- vector("list", k_folds)
  names(folds) <- paste0("fold_", seq_len(k_folds))
  
  for (k in seq_len(k_folds)) {
    folds[[k]] <- data[fold_assignments == k, , drop = FALSE]
  }
  
  return(folds)
}

cv_split_dps_no_target <- function(data, target, seed, k_folds, ...) {
  check_target_column(data, target)
  
  if (k_folds < 2 || bitwAnd(k_folds, k_folds - 1L) != 0L) {
    stop("k_folds must be a power of 2 (2, 4, 8, 16, ...)")
  }
  
  levels <- log2(k_folds)
  
  X <- data[, setdiff(names(data), target), drop = FALSE]
  
  result <- dps(A = as.matrix(X), levels = levels, labs = NULL)
  
  fold_assignments <- result$R
  
  folds <- vector("list", k_folds)
  names(folds) <- paste0("fold_", seq_len(k_folds))
  
  for (k in seq_len(k_folds)) {
    folds[[k]] <- data[fold_assignments == k, , drop = FALSE]
  }
  
  return(folds)
}


dps <- function(A, levels = 3, labs = NULL) {
  n <- nrow(A)
  
  if (is.null(labs)) labs <- rep(1, n)
  
  # Renumber labels to start from 1
  if (min(labs) < 1) labs <- labs + 1 + abs(min(labs))
  u <- unique(labs)
  t <- rep(NA, max(u))
  t[u] <- seq_along(u)
  labs <- t[labs]
  
  H    <- matrix(0, nrow = levels, ncol = n)
  idxs <- vector("list", levels + 1)
  idxs[[1]] <- list(seq_len(n))
  
  for (i in seq_len(levels)) {
    idxs[[i + 1]] <- vector("list", 2^i)
    for (j in seq_len(2^(i - 1))) {
      current_idx <- idxs[[i]][[j]]
      t_split <- dps_helper(A[current_idx, , drop = FALSE], labs[current_idx])
      idxs[[i + 1]][[2 * j - 1]] <- current_idx[t_split[[1]]]
      idxs[[i + 1]][[2 * j]]     <- current_idx[t_split[[2]]]
    }
    for (j in seq_along(idxs[[i + 1]])) {
      H[i, idxs[[i + 1]][[j]]] <- j
    }
  }
  
  R <- H[levels, ]
  return(list(R = R, H = H))
}

dps_helper <- function(A, labs) {
  c_classes <- max(labs)
  cidx <- lapply(seq_len(c_classes), function(i) which(labs == i))
  csiz <- sapply(cidx, length)
  
  # If classes too small, switch to classless mode
  if (any(csiz <= 2)) {
    c_classes <- 1
    cidx <- list(seq_len(nrow(A)))
  }
  
  siz <- c(0, 0)
  idx <- vector("list", c_classes)
  
  for (i in seq_len(c_classes)) {
    BI <- cidx[[i]]
    B  <- A[BI, , drop = FALSE]
    m  <- length(BI)
    mask <- rep(TRUE, m)
    
    # Distance matrix
    BB   <- rowSums(B * B)
    D    <- outer(BB, BB, "+") - 2 * tcrossprod(B)
    diag(D) <- Inf
    Dorg <- D
    
    idx[[i]] <- matrix(NA, nrow = 2, ncol = ceiling(m / 2))
    
    j <- 0
    for (jj in seq_len(floor(m / 2))) {
      j <- jj
      
      # Find two closest objects
      min_per_col <- apply(D, 2, min)
      J <- which.min(min_per_col)
      I <- which.min(D[, J])
      
      mask[I] <- FALSE
      mask[J] <- FALSE
      
      # Split to maximally increase coverage of both subsets
      prev1 <- idx[[i]][1, seq_len(jj - 1), drop = FALSE]
      prev2 <- idx[[i]][2, seq_len(jj - 1), drop = FALSE]
      prev1 <- prev1[!is.na(prev1)]
      prev2 <- prev2[!is.na(prev2)]
      
      mean_safe <- function(x) if (length(x) == 0) 0 else mean(x)
      
      score_straight <- mean_safe(Dorg[I, prev1]) + mean_safe(Dorg[J, prev2])
      score_swap     <- mean_safe(Dorg[I, prev2]) + mean_safe(Dorg[J, prev1])
      
      if (score_straight < score_swap) {
        idx[[i]][1, jj] <- J
        idx[[i]][2, jj] <- I
      } else {
        idx[[i]][1, jj] <- I
        idx[[i]][2, jj] <- J
      }
      
      D[I, ] <- Inf; D[, I] <- Inf
      D[J, ] <- Inf; D[, J] <- Inf
    }
    if (j == 0) j <- 0
    
    # Handle odd number of points
    if (sum(mask) > 0) {
      I <- which(mask)
      if (siz[1] < siz[2]) {
        idx[[i]][1, ncol(idx[[i]])] <- I
      } else if (siz[1] > siz[2]) {
        idx[[i]][2, ncol(idx[[i]])] <- I
      } else {
        prev1 <- idx[[i]][1, seq_len(j), drop = FALSE]
        prev2 <- idx[[i]][2, seq_len(j), drop = FALSE]
        prev1 <- prev1[!is.na(prev1)]
        prev2 <- prev2[!is.na(prev2)]
        mean_safe <- function(x) if (length(x) == 0) 0 else mean(x)
        if (mean_safe(Dorg[I, prev1]) < mean_safe(Dorg[I, prev2])) {
          idx[[i]][2, j + 1] <- I
        } else {
          idx[[i]][1, j + 1] <- I
        }
      }
    }
    
    # Map back to dataset indices
    valid1 <- !is.na(idx[[i]][1, ])
    valid2 <- !is.na(idx[[i]][2, ])
    idx[[i]][1, valid1] <- BI[idx[[i]][1, valid1]]
    idx[[i]][2, valid2] <- BI[idx[[i]][2, valid2]]
    
    siz[1] <- siz[1] + sum(valid1)
    siz[2] <- siz[2] + sum(valid2)
  }
  
  idx_combined <- do.call(cbind, idx)
  
  list(
    as.integer(idx_combined[1, !is.na(idx_combined[1, ])]),
    as.integer(idx_combined[2, !is.na(idx_combined[2, ])])
  )
}

# Helper Functions --------------------------------------------------------

check_target_column <- function(data, target) {
  if (!target %in% names(data)) {
    stop(paste0("Error: Target column '", target, "' not found in the dataset."))
  }
}

# Splits data into 4 sets. One secret random split of size test_size. Then 
# training,validation and test using custom splitter and passed sizes in ellipsis("...")
fourway_split_data_with_splitter <- function(secret_size = 0.2, split_func, data, target, seed, 
                                             train_size, val_size, test_size, ...) {
  # Set seed for reproducibility of the outer split
  set.seed(seed)
  # Perform the initial random secret holdout test split
  n <- nrow(data)
  indices <- sample(seq_len(n), size = floor(secret_size * n))
  
  secret_test <- data[indices, ]
  remaining_data <- data[-indices, ]
  
  # Save original indexing
  original_rownames <- rownames(remaining_data)
  # Reset indexing
  rownames(remaining_data) <- NULL
  # Call the specialized split function on the remaining data using
  inner_splits <- split_func(data = remaining_data, target=target, seed = seed,
                             train_size=train_size, val_size=val_size, test_size=test_size,...)
  
  # Restore original row names using the positional index as a lookup
  for (split_name in names(inner_splits)) {
    idx <- as.integer(rownames(inner_splits[[split_name]]))
    rownames(inner_splits[[split_name]]) <- original_rownames[idx]
  }
  
  # Append the secret test set to the list and return
  inner_splits$secret_test <- secret_test
  return(inner_splits)
}

fourway_split_data_with_splitter_cv <- function(secret_size = 0.2, split_func, data, target, seed, 
                                             k_folds, ...) {
  # Set seed for reproducibility of the outer split
  set.seed(seed)
  # Perform the initial random secret holdout test split
  n <- nrow(data)
  indices <- sample(seq_len(n), size = floor(secret_size * n))
  
  secret_test <- data[indices, ]
  remaining_data <- data[-indices, ]
  
  # Save original indexing
  original_rownames <- rownames(remaining_data)
  # Reset indexing
  rownames(remaining_data) <- NULL
  # Call the specialized split function on the remaining data using
  inner_splits <- split_func(data = remaining_data, target=target, seed = seed,
                             k_folds = k_folds,...)
  
  # Restore original row names using the positional index as a lookup
  for (split_name in names(inner_splits)) {
    idx <- as.integer(rownames(inner_splits[[split_name]]))
    rownames(inner_splits[[split_name]]) <- original_rownames[idx]
  }
  
  # Append the secret test set to the list and return
  inner_splits$secret_test <- secret_test
  return(inner_splits)
}
