# ==============================================================================
# Package helpers
# ==============================================================================

ensure_cran_packages <- function(packages) {
  for (pkg in unique(packages)) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  invisible(TRUE)
}

ensure_github_package <- function(package, repo) {
  if (requireNamespace(package, quietly = TRUE)) return(invisible(TRUE))
  ensure_cran_packages("remotes")
  remotes::install_github(repo, upgrade = "never")
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Package '", package, "' could not be installed from ", repo, ".")
  }
  invisible(TRUE)
}
