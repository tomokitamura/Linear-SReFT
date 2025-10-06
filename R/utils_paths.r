# R/utils_paths.R
ensure_dirs <- function() {
  if (!dir.exists("results")) dir.create("results", recursive = TRUE)
  if (!dir.exists("plots"))   dir.create("plots",   recursive = TRUE)
}
path_results <- function(...) file.path("results", ...)
path_plots   <- function(...) file.path("plots",   ...)
