# ==============================================================================
# One-time installer for the R packages used by the replication code.
#   Rscript R/install_dependencies.R
# The two selective-inference comparators are installed from GitHub at fixed
# tags: PanelKmeansInference v0.2.4 (SCI-PK) and ClusterwiseInference v0.3.0
# (SCI-PCR). The Yun-He source files are shipped under Data/External/YunHe and
# additionally need the GitHub packages KmeansInference and bazar.
# ==============================================================================

cran <- c(
  "here", "dplyr", "tidyr", "ggplot2", "ggrepel", "openxlsx", "MASS",
  "intervals", "pracma", "corpcor", "proxy", "Rcpp", "remotes",
  "future", "VisCollin", "frenchdata"
)
for (pkg in cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
}
if (!requireNamespace("KmeansInference", quietly = TRUE)) remotes::install_github("yiqunchen/KmeansInference")
if (!requireNamespace("bazar", quietly = TRUE)) remotes::install_github("paulponcet/bazar")

# Comparators: install the tagged release unless exactly that commit is installed.
pinned <- list(
  list(pkg = "PanelKmeansInference", repo = "akoguzhan/PanelKmeansInference", ref = "v0.2.4",
       sha = "b8d4c62f50f5a30b578b5bfa18b651ffe9e8e32e"),
  list(pkg = "ClusterwiseInference", repo = "akoguzhan/ClusterwiseInference", ref = "v0.3.0",
       sha = "6f55ef4fd2e8db7bd195bea708ded0f1c9ca976d")
)
for (p in pinned) {
  installed_sha <- if (requireNamespace(p$pkg, quietly = TRUE)) utils::packageDescription(p$pkg)$RemoteSha else NULL
  if (is.null(installed_sha) || !identical(installed_sha, p$sha)) {
    remotes::install_github(paste0(p$repo, "@", p$ref), upgrade = "never", force = TRUE)
  }
  installed_sha <- utils::packageDescription(p$pkg)$RemoteSha
  if (!identical(installed_sha, p$sha)) {
    stop(p$pkg, ": installed commit ", installed_sha, " differs from ", p$sha, " (tag ", p$ref, ").")
  }
}
message("All dependencies are installed.")
