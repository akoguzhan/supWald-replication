# ==============================================================================
# Parallel helpers.
#
# Design choices, each addressing a measured problem:
#
# 1. Workers are started once per R session and reused. Calling
#    future::plan(multisession) again replaces every worker process, and each
#    replacement then has to reload the external comparator code.
#
# 2. No per-element progress relay. Progress is reported from the main session
#    as plain lines, one per finished chunk and at most every PROGRESS_SECONDS.
#    Relaying a progress update from the workers for every element produced
#    tens of thousands of console redraws per null calibration, which the
#    RStudio console cannot absorb.
#
# 3. Work is split into chunks that are handed out as workers become free, so
#    a worker that draws expensive cells does not hold up the others.
#
# 4. Optional checkpointing: each finished element is saved to disk, and a
#    rerun with the same checkpoint directory loads finished elements instead
#    of recomputing them.
#
# 5. If the call ends with an error or is interrupted, the workers are shut
#    down, so stopping a run actually stops the computation.
#
# Sequential execution uses a plain loop and never loads future.
# ==============================================================================

PROGRESS_SECONDS <- 30

sw_prepare_parallel <- function() {
  if (!PARALLEL_ENABLED || PARALLEL_WORKERS <= 1L) {
    return(invisible(1L))
  }
  if (!requireNamespace("future", quietly = TRUE)) {
    install.packages("future", repos = "https://cloud.r-project.org")
  }
  same_session <- identical(getOption("supwald.plan.pid"), Sys.getpid())
  same_size <- identical(getOption("supwald.plan.workers"), as.integer(PARALLEL_WORKERS))
  is_multisession <- inherits(future::plan(), "multisession")
  if (same_session && same_size && is_multisession) {
    return(invisible(PARALLEL_WORKERS))
  }
  future::plan(future::multisession, workers = PARALLEL_WORKERS)
  options(
    supwald.plan.pid = Sys.getpid(),
    supwald.plan.workers = as.integer(PARALLEL_WORKERS)
  )
  invisible(PARALLEL_WORKERS)
}

sw_parallel_active <- function() {
  isTRUE(PARALLEL_ENABLED) && PARALLEL_WORKERS > 1L &&
    !isTRUE(getOption("supwald.in_worker", FALSE))
}

sw_shutdown_parallel <- function() {
  if (requireNamespace("future", quietly = TRUE)) {
    try(future::plan(future::sequential), silent = TRUE)
  }
  options(supwald.plan.pid = NULL, supwald.plan.workers = NULL)
  invisible(NULL)
}

sw_parallel_status <- function() {
  message(
    "Parallelization: ", if (sw_parallel_active()) "enabled" else "disabled",
    "; workers = ", if (sw_parallel_active()) PARALLEL_WORKERS else 1L
  )
  invisible(PARALLEL_WORKERS)
}

# ------------------------------------------------------------------------------
# Progress reporting: plain lines, throttled.
# ------------------------------------------------------------------------------

.sw_fmt_secs <- function(s) {
  s <- max(0, round(s))
  h <- s %/% 3600; m <- (s %% 3600) %/% 60; sec <- s %% 60
  if (h > 0) sprintf("%dh%02dm", h, m) else if (m > 0) sprintf("%dm%02ds", m, sec) else sprintf("%ds", sec)
}

.sw_reporter <- function(label, total, already = 0L) {
  e <- new.env(parent = emptyenv())
  e$label <- label; e$total <- total; e$done <- already; e$start_done <- already
  e$t0 <- Sys.time(); e$last <- Sys.time() - PROGRESS_SECONDS - 1
  e$last_pct <- -1
  message(label, ": ", total, " units",
          if (already > 0L) paste0(" (", already, " loaded from checkpoint)") else "")
  e
}

.sw_report <- function(e, add, force = FALSE) {
  e$done <- e$done + add
  pct <- floor(100 * e$done / max(1L, e$total))
  now <- Sys.time()
  due <- as.numeric(difftime(now, e$last, units = "secs")) >= PROGRESS_SECONDS
  if (force || (due && pct > e$last_pct) || e$done >= e$total) {
    elapsed <- as.numeric(difftime(now, e$t0, units = "secs"))
    fresh <- e$done - e$start_done
    eta <- if (fresh > 0 && e$done < e$total) elapsed / fresh * (e$total - e$done) else 0
    message(sprintf("  %s: %d/%d (%d%%)  elapsed %s  remaining ~%s",
                    e$label, e$done, e$total, pct,
                    .sw_fmt_secs(elapsed), .sw_fmt_secs(eta)))
    e$last <- now; e$last_pct <- pct
  }
  invisible(e)
}

# ------------------------------------------------------------------------------
# Checkpoint helpers.
# ------------------------------------------------------------------------------

.sw_unit_file <- function(dir, i) file.path(dir, sprintf("unit_%06d.rds", i))

.sw_load_checkpoints <- function(dir, n) {
  out <- vector("list", n); have <- logical(n)
  if (is.null(dir) || !dir.exists(dir)) return(list(out = out, have = have))
  for (i in seq_len(n)) {
    f <- .sw_unit_file(dir, i)
    if (file.exists(f)) {
      val <- tryCatch(readRDS(f), error = function(e) NULL)
      if (!is.null(val)) { out[[i]] <- val; have[i] <- TRUE }
    }
  }
  list(out = out, have = have)
}

.sw_save_unit <- function(dir, i, value) {
  if (is.null(dir)) return(invisible(NULL))
  f <- .sw_unit_file(dir, i)
  tmp <- paste0(f, ".tmp")
  saveRDS(value, tmp)
  file.rename(tmp, f)
  invisible(NULL)
}

# Directory name that changes whenever any of the supplied settings change, so
# checkpoints from a run with different settings are never reused.
sw_checkpoint_dir <- function(name, settings, root = SIM_RESULTS_DIR) {
  txt <- paste(names(settings), vapply(settings, function(v) paste(format(v), collapse = ","),
                                       character(1L)), sep = "=", collapse = ";")
  tf <- tempfile(); writeLines(txt, tf)
  hash <- substr(unname(tools::md5sum(tf)), 1L, 10L)
  unlink(tf)
  dir <- file.path(root, "checkpoints", paste0(name, "_", hash))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(txt, file.path(dir, "settings.txt"))
  dir
}

# ------------------------------------------------------------------------------
# Main entry point.
#
# X, FUN, ...      as in lapply.
# label            text for the progress lines.
# chunk_size       elements per task sent to a worker. Default: about four tasks
#                  per worker, or one element per task when checkpointing.
# checkpoint_dir   if not NULL, each finished element is saved there and
#                  elements already saved are loaded rather than recomputed.
# future_seed, future_scheduling  accepted for compatibility and ignored:
#                  every computation in this project sets its own seed, so
#                  results do not depend on how the work is scheduled.
# ------------------------------------------------------------------------------

sw_parallel_lapply <- function(X, FUN, ..., label = "Progress",
                               chunk_size = NULL, checkpoint_dir = NULL,
                               future_seed = TRUE, future_scheduling = 1) {
  n <- length(X)
  if (n == 0L) return(list())

  if (isTRUE(getOption("supwald.in_worker", FALSE))) {
    return(lapply(X, FUN, ...))
  }

  if (!is.null(checkpoint_dir)) dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  ck <- .sw_load_checkpoints(checkpoint_dir, n)
  out <- ck$out
  todo <- which(!ck$have)
  rep_env <- .sw_reporter(label, n, already = sum(ck$have))
  if (!length(todo)) {
    .sw_report(rep_env, 0L, force = TRUE)
    return(out)
  }

  # Sequential path.
  if (!sw_parallel_active()) {
    for (i in todo) {
      out[[i]] <- FUN(X[[i]], ...)
      .sw_save_unit(checkpoint_dir, i, out[[i]])
      .sw_report(rep_env, 1L)
    }
    return(out)
  }

  # Parallel path.
  sw_prepare_parallel()
  workers <- future::nbrOfWorkers()
  if (is.null(chunk_size)) {
    chunk_size <- if (!is.null(checkpoint_dir)) 1L else max(1L, ceiling(length(todo) / (4L * workers)))
  }
  chunks <- split(todo, ceiling(seq_along(todo) / chunk_size))
  dots <- list(...)

  completed <- FALSE
  on.exit(if (!completed) {
    message("Stopping workers.")
    sw_shutdown_parallel()
  }, add = TRUE)

  # future(seed = TRUE) switches the worker to L'Ecuyer-CMRG, under which
  # set.seed(s) produces different draws than under the default
  # Mersenne-Twister. Every computation here seeds itself, so the main
  # session's RNG kind is restored in the worker: results are then identical
  # whether the run is sequential or parallel, and whatever the worker count.
  rng_kind <- RNGkind()
  run_chunk <- function(xs, FUN, dots, rng_kind) {
    options(supwald.in_worker = TRUE)
    RNGkind(rng_kind[1L], rng_kind[2L], rng_kind[3L])
    lapply(xs, function(x) do.call(FUN, c(list(x), dots)))
  }

  queue <- seq_along(chunks)
  active <- list()
  while (length(queue) || length(active)) {
    if (length(active)) {
      finished <- names(active)[vapply(active, future::resolved, logical(1L))]
      for (key in finished) {
        k <- as.integer(key)
        vals <- future::value(active[[key]])
        idx <- chunks[[k]]
        for (j in seq_along(idx)) {
          out[[idx[j]]] <- vals[[j]]
          .sw_save_unit(checkpoint_dir, idx[j], vals[[j]])
        }
        active[[key]] <- NULL
        .sw_report(rep_env, length(idx))
      }
    }
    while (length(queue) && length(active) < workers) {
      k <- queue[1L]; queue <- queue[-1L]
      xs <- X[chunks[[k]]]
      active[[as.character(k)]] <- future::future(run_chunk(xs, FUN, dots, rng_kind), seed = TRUE)
    }
    if (length(active)) Sys.sleep(0.2)
  }

  completed <- TRUE
  out
}
