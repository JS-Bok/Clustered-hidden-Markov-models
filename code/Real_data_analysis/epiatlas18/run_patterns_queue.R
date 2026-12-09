# Place beside run_patterns.R and run.R. Use the same CLI and results directory.
defer_threshold <- 0.5
deferred_status <- 75L

publish_lines <- function(path, value) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  writeLines(value, tmp)
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
}

screen_sample <- function(input, out, key) {
  keyfile <- file.path(out, "run.key")
  checkpoint <- file.exists(keyfile)
  if (checkpoint) {
    if (!identical(readLines(keyfile), key)) stop("Sample checkpoint key differs.")
  } else {
    publish_lines(keyfile, key)
  }
  cached <- file.path(out, "initialization.rds")
  init <- if (checkpoint && file.exists(cached)) readRDS(cached) else {
    info <- .roadmap_headers(input, basename(input))
    stopifnot(identical(names(info$files), chromosomes),
              setequal(info$marks, c("H3K27ac","H3K27me3","H3K36me3","H3K4me1","H3K4me3","H3K9me3")))
    pattern_initialization(read_pattern_bins(info))
  }
  A <- init$A
  stopifnot(is.matrix(A), nrow(A) > 0L, nrow(A) == ncol(A), all(is.finite(diag(A))))
  minimum <- min(diag(A))
  message(sprintf("%s: M=%d, min initial self-transition=%.10g", basename(input), nrow(A), minimum))
  if (minimum > defer_threshold) {
    # The sample lock is held here. A durable decision also covers interruption
    # between this write and the scheduler observing the child's exit status.
    publish_lines(file.path(out, "deferred.once"), c(key, sprintf("%.17g", minimum)))
    return(deferred_status)
  }
  0L
}

queue_batch <- function(repo, opts, script, fit, shared, rscript, flock) {
  manifest <- read_manifest(opts$data)
  versions <- vapply(manifest, function(x) x$version[1L], "")
  ids <- names(manifest)
  if (length(opts$sample)) {
    ids <- sub("[.][0-9]+$", "", opts$sample)
    if (anyDuplicated(ids) || !all(ids %in% names(manifest)) ||
        !all(opts$sample == ids | opts$sample == versions[ids])) stop("Unknown or duplicate sample ID.")
  }
  # Same model and dependency bytes as run_patterns.R, including user settings.
  paths <- c(fit, shared, sort(list.files(file.path(repo, "code/Functions"), "[.]R$",
                                         full.names = TRUE), method = "radix"))
  hashes <- vapply(paths, function(f) sha256(readBin(f, "raw", n = file.size(f))), "")
  method <- sha256(paste(c("epiatlas_patterns_all23", chromosomes, unname(hashes)), collapse = "\n"))
  batch_key <- file.path(opts$results, "analysis.key")
  if (file.exists(batch_key)) {
    if (!identical(readLines(batch_key), method)) stop("Different model code or configuration in --results.")
  } else {
    publish_lines(batch_key, method)
  }
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  check <- processx::run(rscript, c(fit, "--check"), wd = repo, stdout = "", stderr = "2>&1",
                         error_on_status = FALSE)
  if (check$status != 0L) return(check$status)
  out <- setNames(file.path(opts$results, versions), names(versions))
  keys <- vapply(ids, function(id)
    sha256(paste0(method, versions[[id]], paste0(manifest[[id]]$hash, collapse = ""))), "")
  names(keys) <- ids
  # On restart, never put an already deferred sample ahead of unscreened samples.
  marked <- file.exists(file.path(out[ids], "deferred.once"))
  deferred <- ids[marked]
  timestamps <- file.mtime(file.path(out[deferred], "deferred.once"))
  pending <- c(ids[!marked], deferred[order(timestamps)])
  checked <- setNames(rep(FALSE, length(ids)), ids)
  start_job <- function(id, stage) {
    version <- versions[[id]]
    input <- file.path(opts$data, version)
    dest <- out[[id]]
    key <- keys[[id]]
    if (!checked[[id]]) {
      entry <- manifest[[id]]
      files <- file.path(input, paste0(version, "_", entry$chr, "_binary.txt.gz"))
      if (!identical(unname(tools::md5sum(files)), entry$hash)) stop("Missing input or MD5 mismatch.")
      dir.create(dest, showWarnings = FALSE)
      keyfile <- file.path(dest, "run.key")
      if (file.exists(keyfile)) {
        if (!identical(readLines(keyfile), key)) stop("Sample checkpoint key differs.")
        if (file.exists(file.path(dest, "summary.tsv"))) return(NULL)
      }
      checked[[id]] <<- TRUE
    }
    marker <- file.path(dest, "deferred.once")
    if (stage == "screen" && file.exists(marker)) {
      record <- readLines(marker)
      if (length(record) != 2L || !identical(record[1L], key)) stop("Invalid deferral record.")
      stage <- "fit"
      message(id, " RETURNED: fitting after one deferral")
    }
    screen <- stage == "screen"
    argv <- if (screen) c(script, "--screen", input, dest, key) else c(fit, input, dest, key, opts$cores)
    log <- file.path(dest, if (screen) "queue_screen.log" else "fit.log")
    child <- processx::process$new(flock, c("-n", "-F", file.path(dest, ".fit.lock"), rscript, argv),
                                    wd = repo, stdout = log, stderr = "2>&1", cleanup_tree = TRUE)
    list(child = child, stage = stage, log = log)
  }
  active <- list()
  failures <- 0L
  launch <- function(id, stage) {
    job <- tryCatch(start_job(id, stage), error = identity)
    if (inherits(job, "error")) {
      message(id, " FAILED: ", conditionMessage(job))
      failures <<- failures + 1L
    } else if (is.null(job)) {
      message(id, " already completed")
    } else {
      active[[id]] <<- job
    }
  }
  message(sprintf("%d samples; jobs=%d, cores=%d; defer once if all initial diagonals > %g",
                  length(ids), opts$jobs, opts$cores, defer_threshold))
  head <- 1L
  while (head <= length(pending) || length(active)) {
    while (head <= length(pending) && length(active) < opts$jobs) {
      id <- pending[head]
      head <- head + 1L
      launch(id, "screen")
    }
    for (id in names(active)) {
      job <- active[[id]]
      if (job$child$is_alive()) next
      status <- job$child$get_exit_status()
      active[[id]] <- NULL
      summary_file <- file.path(out[[id]], "summary.tsv")
      if (job$stage == "screen" && identical(status, deferred_status) &&
          file.exists(file.path(out[[id]], "deferred.once"))) {
        pending <- c(pending, id)
        message(id, " DEFERRED: moved to queue tail")
      } else if (job$stage == "screen" && identical(status, 0L)) {
        launch(id, "fit")
      } else if (job$stage == "fit" && identical(status, 0L) && file.exists(summary_file)) {
        message(id, " ", read.delim(summary_file)$status)
      } else {
        failures <- failures + 1L
        message(id, " FAILED: see ", job$log)
      }
    }
    if (length(active)) Sys.sleep(0.25)
  }
  tables <- file.path(out, "summary.tsv")
  tables <- tables[file.exists(tables)]
  if (length(tables)) {
    summaries <- lapply(tables, readLines)
    publish_lines(file.path(opts$results, "summary.tsv"),
                  c(summaries[[1L]][1L], unlist(lapply(summaries, "[", -1L), use.names = FALSE)))
  }
  message(sprintf("%d/%d results, %d selected jobs failed.", length(tables), length(manifest), failures))
  as.integer(failures > 0L)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(args %in% c("-h", "--help"))) {
    cat("Rscript code/Real_data_analysis/epiatlas18/run_patterns_queue.R [--jobs 6] [--cores 8]\n",
        "  [--sample ID ...] [--data DIR] [--results DIR]\n",
        "Default output: results/epiatlas_patterns_all23\n", sep = "")
    quit(status = 0L)
  }
  script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]),
                          winslash = "/")
  repo <- dirname(dirname(dirname(dirname(script))))
  fit <- file.path(dirname(script), "run_patterns.R")
  shared <- file.path(dirname(script), "run.R")
  source(shared)
  if (identical(args[1L], "--screen")) {
    stopifnot(length(args) == 4L)
    source(fit)
    source(file.path(repo, "code/Functions/Roadmap_preprocessing.R"))
    quit(status = screen_sample(args[2L], args[3L], args[4L]))
  }
  locked <- identical(args[1L], "--batch-locked")
  if (locked) args <- args[-1L]
  opts <- parse_options(c("--jobs", "6", "--cores", "8", "--results",
                          file.path(repo, "results/epiatlas_patterns_all23"), args), repo)
  dir.create(opts$results, recursive = TRUE, showWarnings = FALSE)
  opts$results <- normalizePath(opts$results, winslash = "/", mustWork = TRUE)
  opts$data <- normalizePath(opts$data, winslash = "/", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  flock <- unname(Sys.which("flock"))
  if (!nzchar(flock)) stop("The batch launcher requires Linux flock.")
  if (locked) quit(status = queue_batch(repo, opts, script, fit, shared, rscript, flock))
  result <- processx::run(flock, c("-n", "-E", "73", "-F", file.path(opts$results, ".batch.lock"),
                                   rscript, script, "--batch-locked", args),
                          stdout = "", stderr = "2>&1", error_on_status = FALSE)
  if (result$status == 73L) message("Another batch owns this results directory.")
  quit(status = result$status)
}
