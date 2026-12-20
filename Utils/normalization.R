# Normalize a given split returned by a splitter (see splitter.R) by zscoring
normalize_split <- function(splits, target = NULL){
  if (!("train" %in% names(splits)) || !("test" %in% names(splits))) {
    stop("Input must be a list with at least 'train' and 'test' elements.")
  }
  
  train <- splits$train
  validation <- splits$validation
  test <- splits$test
  
  # Identify numeric columns, excluding target if specified
  numeric_cols <- sapply(train, is.numeric)
  if (!is.null(target)) {
    numeric_cols[target] <- FALSE
  }
  
  # Compute mean and sd from the TRAINING set only.
  means <- sapply(train[, numeric_cols, drop = FALSE], mean, na.rm = TRUE)
  sds   <- sapply(train[, numeric_cols, drop = FALSE], sd, na.rm = TRUE)
  
  scale_z <- function(df) {
    # Check if validation is needed in this split
    if (is.null(df)) return(NULL)
    df_scaled <- df
    df_scaled[, numeric_cols] <- scale(df[, numeric_cols, drop = FALSE], center = means, scale = sds)
    df_scaled
  }
  
  splits$train <- scale_z(train)
  splits$validation <- scale_z(validation)
  splits$test <- scale_z(test)
  
  # For the 4 way experiments that have one
  if (!is.null(splits$secret_test)) {
    splits$secret_test <- scale_z(splits$secret_test)
  }
  
  return(splits)
}

# Normalize entire dataset, only used to obtain results with no split
normalize_dataset <- function(df, target = NULL) {
  num_cols <- sapply(df, is.numeric)
  if (!is.null(target)) num_cols[target] <- FALSE
  
  df_scaled <- df
  df_scaled[, num_cols] <- scale(df[, num_cols, drop = FALSE])
  
  return(as.data.frame(df_scaled))
}