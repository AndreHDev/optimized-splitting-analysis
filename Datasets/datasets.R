# Loads all datasets in a unified way. Also takes care of prepossessing steps.
# Raw data files have to be downloaded separately.

library(here)
library(MASS)
library(readxl)
library(caret)

# File paths
dataset_paths <- list(
  cancer = here::here("Datasets", "wdbc.data"),
  phaeno = here::here("Datasets", "Phaeno_125.xlsx"),
  liver = here::here("Datasets", "liver.csv"),
  bodyfat = here::here("Datasets", "bodyfat.csv"),
  diabetes = here::here("Datasets", "diabetes.csv")
)

# Classification datasets
cancer_dataset <- function(){
  cancer_data <- read.table(dataset_paths$cancer, sep = ",")
  colnames(cancer_data) <- c(
    "ID", "Diagnosis",
    "radius1", "texture1", "perimeter1", "area1", "smoothness1", "compactness1", "concavity1", "concave_points1",
    "symmetry1", "fractal_dimension1",
    "radius2", "texture2", "perimeter2", "area2", "smoothness2", "compactness2", "concavity2", "concave_points2",
    "symmetry2", "fractal_dimension2",
    "radius3", "texture3", "perimeter3", "area3", "smoothness3", "compactness3", "concavity3", "concave_points3",
    "symmetry3", "fractal_dimension3"
  )
  # Check for correlation
  cancer_data_temp <- cancer_data[, !(names(cancer_data) %in% "Diagnosis")]
  caret <- find_variables_to_drop_caret(cancer_data_temp, cutoff = 0.7)
  
  cancer_data <- cancer_data[,!(names(cancer_data) %in% caret$vars_to_drop )]
  
  cancer_data$Diagnosis <- as.factor(cancer_data$Diagnosis)
  cancer_data <- cancer_data[, -which(names(cancer_data) == "ID")]
  
  return(list(as.data.frame(cancer_data), "Diagnosis"))
}

phaeno_125_dataset <- function(){
  phaeno_data <- read_excel(dataset_paths$phaeno)
  cols_needed <- c("Geschlecht", "vonFrey", "Hitze", "nKaelte", "Druck", "Strom")
  phaeno_data <- phaeno_data[, cols_needed]
  
  # Rename
  colnames(phaeno_data) <- c("Sex", "VonFrey", "Heat", "Cold", "Pressure", "Current")
  
  # Check for correlation
  phaeno_data_temp <- phaeno_data[, !(names(phaeno_data) %in% "Sex")]
  caret <- find_variables_to_drop_caret(phaeno_data_temp, cutoff = 0.7)
  
  # Remove highly correlated features
  phaeno_data <- phaeno_data[, !(names(phaeno_data) %in% caret$vars_to_drop)]
  
  phaeno_data$Sex <- as.factor(phaeno_data$Sex)
  
  return(list(as.data.frame(phaeno_data), "Sex"))  
}

liver_dataset <- function(){
  liver_data <- read.table(dataset_paths$liver, sep=",", header = TRUE)
  liver_data$Gender <- as.factor(liver_data$Gender)
  liver_data$Cancer <- as.factor(liver_data$Cancer)
  liver_data <- na.omit(liver_data)
  
  liver_data_temp <- liver_data[, !(names(liver_data) %in% c("Cancer","Gender"))]
  caret <- find_variables_to_drop_caret(liver_data_temp, cutoff = 0.7)
  liver_data <- liver_data[,!(names(liver_data) %in% caret$vars_to_drop )]
  
  liver_data$Gender <- NULL
  
  # Reset Ids
  rownames(liver_data) <- NULL
  
  return(list(as.data.frame(liver_data), "Cancer"))
}

# Regression Datasets
bodyfat_dataset <- function() {
  bodyfat_data <- read.csv(dataset_paths$bodyfat, stringsAsFactors = FALSE)
  
  # Remove Density since it's used in calculating BodyFat
  bodyfat_data <- bodyfat_data[, !(names(bodyfat_data) %in% "Density")]
  
  # Remove invalid datapoints
  n_before <- nrow(bodyfat_data)
  invalid <- bodyfat_data$BodyFat <= 0 | bodyfat_data$Height < 40
  bodyfat_data <- bodyfat_data[!invalid, ]
  cat("Removed ", n_before - nrow(bodyfat_data), " invalid observations \n")
  
  # Check for correlation and remove highly correlated features
  bodyfat_data_temp <- bodyfat_data[, !(names(bodyfat_data) %in% "BodyFat")]
  caret <- find_variables_to_drop_caret(bodyfat_data_temp, cutoff = 0.7)
  
  bodyfat_data <- bodyfat_data[, !(names(bodyfat_data) %in% caret$vars_to_drop)]
  
  # BodyFat is continuous, keep as numeric 
  stopifnot(is.numeric(bodyfat_data$BodyFat))
  
  # Reset row names to avoid duplicates
  rownames(bodyfat_data) <- NULL
  
  return(list(as.data.frame(bodyfat_data), "BodyFat"))
}

diabetes_dataset <- function() {
  diabetes_data <- read.csv(dataset_paths$diabetes, stringsAsFactors = FALSE)
  
  # Remove categorical sex variable
  diabetes_data <- diabetes_data[, !(names(diabetes_data) %in% "sex")]
  
  # Check for correlation and remove highly correlated features
  diabetes_data_temp <- diabetes_data[, !(names(diabetes_data) %in% "target")]
  caret <- find_variables_to_drop_caret(diabetes_data_temp, cutoff = 0.7)
  
  diabetes_data <- diabetes_data[, !(names(diabetes_data) %in% caret$vars_to_drop)]
  
  # target is continuous, keep as numeric
  stopifnot(is.numeric(diabetes_data$target))
  
  # Reset row names to avoid duplicates
  rownames(diabetes_data) <- NULL
  
  return(list(as.data.frame(diabetes_data), "target"))
}

# Synthetic datasets
synthetic_dataset1 <- function(){
  mu_class0 <- c(0, 0)
  mu_class1 <- c(1, 1)
  Sigma <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  
  synthetic_data <- generate_norm_data(n_per_class = 50,
                                       mu_class0,
                                       mu_class1,
                                       Sigma,
                                       seed = 42)
  
  theoretical_error <- synthetic_data$theoretical_error
  synthetic_data <- synthetic_data$data
  
  synthetic_data$y <- as.factor(synthetic_data$y)
  
  return(list(synthetic_data,"y",theoretical_error))
}

synthetic_dataset2 <- function(){
  mu_class0 <- c(0, 0)
  mu_class1 <- c(1, 1)
  Sigma <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  
  synthetic_data <- generate_norm_data(n_per_class = 500,
                                       mu_class0,
                                       mu_class1,
                                       Sigma,
                                       seed = 42)
  
  theoretical_error <- synthetic_data$theoretical_error
  synthetic_data <- synthetic_data$data
  
  synthetic_data$y <- as.factor(synthetic_data$y)
  
  return(list(synthetic_data,"y",theoretical_error))
}

synthetic_dataset3 <- function(){
  mu_class0 <- c(0, 0)
  mu_class1 <- c(1, 1)
  Sigma <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  
  synthetic_data <- generate_norm_data(n_per_class = 2500,
                                       mu_class0,
                                       mu_class1,
                                       Sigma,
                                       seed = 42)
  
  theoretical_error <- synthetic_data$theoretical_error
  synthetic_data <- synthetic_data$data
  
  synthetic_data$y <- as.factor(synthetic_data$y)
  
  return(list(synthetic_data,"y",theoretical_error))
}


# Helpers -----------------------------------------------------------
generate_norm_data <- function(n_per_class = 500,
                               mu_class0 = c(0, 0),
                               mu_class1 = c(1, 1),
                               Sigma = matrix(c(1, 0.5, 0.5, 1), nrow = 2),
                               seed = 42) {
  set.seed(seed)
  
  # Generate points for each class
  X0 <- mvrnorm(n_per_class, mu = mu_class0, Sigma = Sigma)
  X1 <- mvrnorm(n_per_class, mu = mu_class1, Sigma = Sigma)
  
  # Combine into data frame with labels
  data <- rbind(
    data.frame(X1 = X0[, 1], X2 = X0[, 2], y = 0),
    data.frame(X1 = X1[, 1], X2 = X1[, 2], y = 1)
  )
  
  theoretical_error <- bayes_error_symmetric(mu_class0, mu_class1, Sigma)
  cat("Bayes error is: ",theoretical_error[[2]])
  
  return(list(data=data, theoretical_error=theoretical_error) )
}

generate_norm_data_unbalanced <- function(n_class0 = 250,
                                          n_class1 = 250,
                                          mu_class0 = c(0, 0),
                                          mu_class1 = c(1, 1),
                                          Sigma = matrix(c(1, 0.5, 0.5, 1), nrow = 2),
                                          seed = 42){
  set.seed(seed)
  
  # Generate points for each class
  X0 <- mvrnorm(n_class0, mu = mu_class0, Sigma = Sigma)
  X1 <- mvrnorm(n_class1, mu = mu_class1, Sigma = Sigma)
  
  # Combine into data frame with labels
  data <- rbind(
    data.frame(X1 = X0[, 1], X2 = X0[, 2], y = 0),
    data.frame(X1 = X1[, 1], X2 = X1[, 2], y = 1)
  )
  
  return(data)
}

# Calculates bayes error if priors are equal, see:
# Ripley, Brian D. Pattern Recognition and Neural Networks. Cambridge University Press, 1996.
bayes_error_symmetric <- function(mu1, mu2, Sigma) {
  # Mahalanobis distance
  diff <- mu1 - mu2
  
  delta <- sqrt(t(diff) %*% solve(Sigma) %*% diff)
  
  # Symmetric equal-prior error rate
  error_rate <- pnorm(-delta / 2)
  
  return(list(
    delta = as.numeric(delta),
    error_rate = as.numeric(error_rate)
  ))
}

# Identify highly correlated variables for removal (caret)
find_variables_to_drop_caret <- function(data, method = "pearson", cutoff = 0.9) {
  # Reports indices and names of highly correlated features (for data thinning).
  corr_matrix <- cor(data, method = method)
  high_corr_indices <- findCorrelation(corr_matrix, cutoff = cutoff)
  high_corr_names <- names(data)[high_corr_indices]
  cat("Highly correlated variables found:\n")
  print(high_corr_names)
  list(
    correlation_matrix = corr_matrix,
    high_correlation_indices = high_corr_indices,
    high_correlation_names = high_corr_names,
    vars_to_drop = high_corr_names
  )
}