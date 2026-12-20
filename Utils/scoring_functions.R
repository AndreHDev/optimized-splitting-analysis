# ==============================================================
# Classification Scoring Functions
# ==============================================================

# Returns percentage of wrongly classified points
bayes_score <- function(pred_probs, true_labels) {
  # Convert factor to 0/1
  y_true <- as.numeric(true_labels) - 1
  
  # Hard predictions using 0.5 threshold (Bayes-optimal for symmetric priors)
  pred_class <- ifelse(pred_probs > 0.5, 1, 0)
  
  # Misclassification rate
  error_rate <- mean(pred_class != y_true)
  return(error_rate)
}
attr(bayes_score, "maximize") <- FALSE

balanced_accuracy <- function(pred_probs, true_labels) {
  y_true <- as.numeric(true_labels) - 1
  pred_class <- ifelse(pred_probs > 0.5, 1, 0)
  
  n_pos <- sum(y_true == 1)
  n_neg <- sum(y_true == 0)
  
  if (n_pos == 0 && n_neg == 0) {
    # No labels at all - genuinely nothing to score
    warning("balanced_accuracy: empty label vector, returning NA")
    return(NA_real_)
  }
  
  if (n_neg == 0) {
    # Only positives present - specificity undefined, score on sensitivity alone
    warning("balanced_accuracy: only positive class present (n_pos:", n_pos, 
            "), scoring on sensitivity only")
    sensitivity <- sum(pred_class == 1 & y_true == 1) / n_pos
    return(sensitivity)
  }
  
  if (n_pos == 0) {
    # Only negatives present - sensitivity undefined, score on specificity alone
    warning("balanced_accuracy: only negative class present (n_neg:", n_neg, 
            "), scoring on specificity only")
    specificity <- sum(pred_class == 0 & y_true == 0) / n_neg
    return(specificity)
  }
  
  # Normal case: both classes present
  sensitivity <- sum(pred_class == 1 & y_true == 1) / n_pos
  specificity <- sum(pred_class == 0 & y_true == 0) / n_neg
  
  score <- (sensitivity + specificity) / 2
  return(score)
}
attr(balanced_accuracy, "maximize") <- TRUE


# ==============================================================
# Regression Scoring Functions
# ==============================================================

# Root Mean Squared Error
rmse <- function(pred_probs, true_labels) {
  errors <- pred_probs - as.numeric(true_labels)
  rmse_val <- sqrt(mean(errors^2, na.rm = TRUE))
  return(rmse_val)
}
attr(rmse, "maximize") <- FALSE

# ==============================================================
# Global list
# ==============================================================
all_scoring_functions <- list(
  bayes_score = bayes_score,
  balanced_accuracy = balanced_accuracy,
  rmse = rmse
)