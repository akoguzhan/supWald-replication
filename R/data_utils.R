# ==============================================================================
# Data/cache utilities. Every external data source in the bundle uses these
# rules so an existing non-empty file in Data/ is never downloaded again.
# ==============================================================================

valid_cached_file <- function(path) {
  file.exists(path) && isTRUE(file.info(path)$size > 0)
}

download_if_missing <- function(url, destfile, label = basename(destfile), quiet = FALSE) {
  dir.create(dirname(destfile), recursive = TRUE, showWarnings = FALSE)
  if (valid_cached_file(destfile)) {
    message(label, " found locally; skipping download: ", destfile)
    return(destfile)
  }
  if (file.exists(destfile)) file.remove(destfile)
  tmp <- paste0(destfile, ".tmp")
  if (file.exists(tmp)) file.remove(tmp)
  message("Downloading ", label, "...")
  ok <- tryCatch({
    utils::download.file(url, tmp, mode = "wb", method = "auto", quiet = quiet)
    TRUE
  }, error = function(e) {
    warning(label, " download failed: ", conditionMessage(e))
    FALSE
  })
  if (!ok || !valid_cached_file(tmp)) {
    if (file.exists(tmp)) file.remove(tmp)
    stop(label, " download failed or produced an empty file.")
  }
  if (!file.rename(tmp, destfile)) {
    file.copy(tmp, destfile, overwrite = TRUE)
    file.remove(tmp)
  }
  destfile
}

load_or_build_rds <- function(path, builder, label = basename(path)) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (valid_cached_file(path)) {
    message(label, " found locally; using cache: ", path)
    return(readRDS(path))
  }
  value <- builder()
  saveRDS(value, path)
  message("Cached ", label, " at: ", path)
  value
}
