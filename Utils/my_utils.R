library(here)
library(yaml)

get_git_commit <- function() {
  commit <- try(system("git rev-parse HEAD", intern = TRUE), silent = TRUE)
  if (inherits(commit, "try-error")) return(NA)
  return(trimws(commit))
}

create_output_directory <- function(output_dir) {
  if (dir.exists(output_dir)) {
    cat("Output directory already exists:\n   ", output_dir, "\n")
    
    answer <- readline(prompt = "Do you want to overwrite it? [Y/n]: ")
    
    
    if (tolower(answer) != "y" && answer != "") {
      stop("Aborted by user — existing folder was not overwritten.", call. = FALSE)
    }
    
    cat("Overwriting existing folder...\n")
  } else {
    dir.create(output_dir, recursive = TRUE)
    cat("Created output directory:", output_dir, "\n")
  }
}

save_experiment_results <- function(output_dir, results_list, config) {
  # Ensure output directory exists
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  # Save each results object
  for (name in names(results_list)) {
    result_path <- file.path(output_dir, paste0(name, ".rds"))
    saveRDS(results_list[[name]], result_path)
    cat("Saved:", result_path, "\n")
  }
  
  # Save configuration as YAML
  config_path <- file.path(output_dir, "config_used.yaml")
  writeLines(as.yaml(config), con = config_path)
  cat("Configuration saved to:", config_path, "\n")
  
  cat("All results saved in:", output_dir, "\n")
}

load_experiment_results <- function(output_dir, result_names, stop_if_missing = TRUE, verbose = TRUE) {
  results <- list()
  
  for (name in result_names) {
    file_path <- file.path(output_dir, paste0(name, ".rds"))
    
    if (!file.exists(file_path)) {
      msg <- paste("Missing result file:", file_path)
      if (stop_if_missing) stop(msg)
      else {
        warning(msg)
        results[[name]] <- NULL
        next
      }
    }
    
    if (verbose) cat("Loading", name, "from", file_path, "...\n")
    results[[name]] <- readRDS(file_path)
  }
  
  if (verbose) cat("All results loaded from:", output_dir, "\n")
  return(results)
}

select_experiment_from_folder <- function(){
  results_root <- here::here("Results")
  
  experiments <- list.dirs(results_root, full.names = FALSE, recursive = FALSE)
  
  if (length(experiments) == 0) {
    stop("No experiment folders found in 'Results/'.")
  }
  
  cat("Available experiments:\n")
  experiment_name <- utils::select.list(
    experiments,
    title = "Select the experiment to visualize:",
    graphics = TRUE
  )
  
  if (experiment_name == "") {
    stop("No experiment selected. Exiting.")
  }
  
  cat("Selected experiment:", experiment_name, "\n")
  return(experiment_name)
}

load_config <- function(config_path){
  if (!file.exists(config_path)) {
    stop("No config file found at: ", config_path)
  }
  
  config <- yaml::read_yaml(config_path)
  cat("Loaded config from:", config_path, "\n")
  return(config)
}

save_plot <- function(path, plot_or_fn) {
  png(path, width = 800, height = 600)
  
  p <- if (is.function(plot_or_fn)) plot_or_fn() else plot_or_fn
  
  if (inherits(p, "ggplot")) print(p)
  else plot(p)
  
  dev.off()
}