library(glmnet)
library(randomForest)
library(e1071)

# ==============================================================
# Classification Models
# ==============================================================

train_rf_model <- function(train, target, ...) {
  formula <- as.formula(paste(target, "~ ."))
  fit <- randomForest(formula, data = train, ...)
  return(fit)
}
predict_rf <- function(fit, test, target) {
  probs <- predict(fit, newdata = test, type = "prob")[, 2]
  return(probs)
}

train_lasso_model <- function(train, target, ...) {
  # Extract feature matrix and convert to numeric matrix
  x_train <- as.matrix(train[, setdiff(names(train), target)])
  
  # Convert factor target to 0/1 numeric
  y_train <- as.numeric(train[[target]]) - 1

  # Fit glmnet with binomial family for classification
  fit <- glmnet(x_train, y_train, family = "binomial", alpha = 1, standardize = FALSE, ...)
  
  return(fit)
}
predict_lasso <- function(fit, test, target) {
  x_test <- as.matrix(test[, setdiff(names(test), target)])
  # Predict probabilities for the positive class
  probs <- predict(fit, newx = x_test, s = fit$lambda.1se, type = "response")[, 1]
  
  return(probs)
}

train_svm_model <- function(train, target, ...) {
  # SVM needs factor
  if (!is.factor(train[[target]])) {
    warning(sprintf("'%s' is not a factor; coercing to factor for classification.", target))
    train[[target]] <- as.factor(train[[target]])
  }
  
  formula <- as.formula(paste(target, "~ ."))
  # probability = TRUE is required so predict() can return class probabilities later
  fit <- svm(formula, data = train, probability = TRUE, type = "C-classification", scale = FALSE, ...)
  return(fit)
}
predict_svm <- function(fit, test, target) {
  preds <- predict(fit, newdata = test, probability = TRUE)
  prob_matrix <- attr(preds, "probabilities")
  
  # Match RF/glmnet convention: last factor level = positive class
  positive_class <- fit$levels[length(fit$levels)]
  
  probs <- prob_matrix[, positive_class]
  return(probs)
}

# ==============================================================
# Regression Models
# ==============================================================
train_rf_regression <- function(train, target, ...) {
  formula <- as.formula(paste(target, "~ ."))
  fit <- randomForest(formula, data = train, ...)
  stopifnot(fit$type == "regression")
  return(fit)
}
predict_rf_regression <- function(fit, test, target) {
  preds <- predict(fit, newdata = test)
  return(preds)
}

train_lasso_regression <- function(train, target, ...) {
  x_train <- as.matrix(train[, setdiff(names(train), target)])
  y_train <- as.numeric(train[[target]])
  
  fit <- glmnet(x_train, y_train, family = "gaussian", alpha = 1, standardize = FALSE, ...)
  return(fit)
}
predict_lasso_regression <- function(fit, test, target) {
  x_test <- as.matrix(test[, setdiff(names(test), target)])
  preds <- predict(fit, newx = x_test, s = fit$lambda.1se)[, 1]
  return(preds)
}

train_svm_regression <- function(train, target, ...) {
  formula <- as.formula(paste(target, "~ ."))
  fit <- svm(formula, data = train, type = "eps-regression", scale = FALSE, ...)
  return(fit)
}
predict_svm_regression <- function(fit, test, target) {
  preds <- predict(fit, newdata = test)
  return(preds)
}