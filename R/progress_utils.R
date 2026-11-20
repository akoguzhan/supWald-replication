# ==============================================================================
# Lightweight progress bars using base R only.
# ============================================================================== 

sw_progress <- function(total, label = "Progress") {
  total <- as.integer(total)
  if (!is.finite(total) || total <= 0L) total <- 1L
  message(label)
  e <- new.env(parent = emptyenv())
  e$total <- total
  e$current <- 0L
  e$pb <- utils::txtProgressBar(min = 0, max = total, initial = 0, style = 3)
  class(e) <- c("sw_progress", class(e))
  e
}

sw_progress_tick <- function(progress, step = 1L) {
  if (is.null(progress) || !inherits(progress, "sw_progress")) return(invisible(progress))
  progress$current <- min(progress$total, progress$current + as.integer(step))
  utils::setTxtProgressBar(progress$pb, progress$current)
  invisible(progress)
}

sw_progress_close <- function(progress) {
  if (!is.null(progress) && inherits(progress, "sw_progress")) {
    if (progress$current < progress$total) {
      progress$current <- progress$total
      utils::setTxtProgressBar(progress$pb, progress$current)
    }
    close(progress$pb)
  }
  invisible(NULL)
}
