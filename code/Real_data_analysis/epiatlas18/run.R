# From the CHMMs root on Linux:
# Rscript code/Real_data_analysis/epiatlas18/run.R --jobs 6 --cores 8
# Add --sample IHECRE00000001 for a pilot using the same output directory.
chromosomes <- paste0("chr", c(1:22, "X"))
cohort_hash <- "43d0156e451d55d939e67e3783acfbf187a11c5b65da292aec6ef7ef6c693498"
sha256 <- function(x) digest::digest(x, algo = "sha256", serialize = FALSE)

parse_options <- function(args, repo) {
  opts <- list(data = file.path(repo, "data/epiatlas_local"), results = file.path(repo, "results/epiatlas18"),
               jobs = 4L, cores = 4L, sample = character(), holdout = c("chr3", "chr11", "chr19"))
  # Support both --jobs 6 and --jobs=6, plus lists such as --sample ID1 ID2.
  args <- unlist(lapply(args, function(s) {
    if (grepl("^--[^=]+=", s)) c(sub("=.*$", "", s), sub("^[^=]*=", "", s)) else s
  }), use.names = FALSE)
  starts <- which(startsWith(as.character(args), "--"))
  if (length(args) && (!length(starts) || starts[1L] != 1L)) stop("Expected a named option.")
  for (i in seq_along(starts)) {
    j <- starts[i]
    end <- c(starts, length(args) + 1L)[i + 1L]
    name <- substring(args[j], 3L)
    if (!name %in% names(opts) || end <= j + 1L) stop("Unknown or empty option: ", args[j])
    value <- args[(j + 1L):(end - 1L)]
    if (!name %in% c("sample", "holdout") && length(value) != 1L) stop("Expected one value for ", args[j])
    if (name %in% c("jobs", "cores")) {
      if (!grepl("^[1-9][0-9]*$", value) || is.na(suppressWarnings(as.integer(value)))) stop("Invalid ", name)
      value <- as.integer(value)
    }
    opts[[name]] <- value
  }
  if (anyDuplicated(opts$holdout) || !all(opts$holdout %in% chromosomes) ||
      length(opts$holdout) >= length(chromosomes)) stop("Choose distinct held-out chromosomes and keep training data.")
  opts
}

read_manifest <- function(data) {
  ids <- sort(readLines(file.path(data, "samples.txt")), method = "radix")
  if (sha256(paste0(ids, "\n", collapse = "")) != cohort_hash) stop("Unexpected GECSI cohort in samples.txt.")
  pattern <- "^([[:xdigit:]]{32})\\s+((IHECRE[0-9]+)\\.[0-9]+)/\\2_(chr[0-9]+|chrX)_binary\\.txt\\.gz$"
  lines <- readLines(file.path(data, "files.md5"))
  parts <- regmatches(lines, regexec(pattern, lines, perl = TRUE))
  if (!all(lengths(parts) == 5L)) stop("Invalid files.md5 entry.")
  p <- do.call(rbind, parts)
  rows <- data.frame(hash = tolower(p[, 2]), version = p[, 3], id = p[, 4], chr = p[, 5])
  by_id <- split(rows, rows$id)
  if (!setequal(names(by_id), ids)) stop("Input samples do not match the cohort.")
  lapply(by_id[ids], function(x) {
    if (length(unique(x$version)) != 1L || nrow(x) != length(chromosomes) ||
        !setequal(x$chr, chromosomes)) stop("Expected one file per chromosome for ", x$id[1L])
    x[match(chromosomes, x$chr), ]
  })
}

method_key <- function(repo, holdout, legacy_header = FALSE) {
  funcs <- file.path(repo, "code/Functions")
  fit <- file.path(repo, "code/Real_data_analysis/epiatlas18/fit_sample.R")
  paths <- sort(c(fit, list.files(funcs, "[.]R$", full.names = TRUE),
                  file.path(funcs, "chromhmm110", c("ChromHMM_parallel.jar", "ExportInformation.class"))),
                method = "radix")
  buf <- charToRaw(paste(holdout, collapse = ","))
  for (p in paths) {
    bytes <- readBin(p, "raw", n = file.size(p))
    if (legacy_header && p == fit) {
      # The launcher rename changed only this comment. Preserve the original byte
      # signature (including LF/CRLF) when reopening an existing run.
      header_end <- match(as.raw(10), bytes) - 1L
      if (bytes[header_end] == as.raw(13)) header_end <- header_end - 1L
      old <- "# Called by run.py from the CHMMs repository root. One R process fits one epigenome."
      bytes <- c(charToRaw(old), bytes[-seq_len(header_end)])
    }
    buf <- c(buf, charToRaw(basename(p)), as.raw(0), digest::digest(bytes, "sha256", serialize = FALSE, raw = TRUE))
  }
  sha256(buf)
}

run_batch <- function(repo, opts, fit, rscript, flock) {
  manifest <- read_manifest(opts$data)
  versions <- vapply(manifest, function(x) x$version[1L], "")
  selected <- names(manifest)
  if (length(opts$sample)) {
    selected <- sub("[.][0-9]+$", "", opts$sample)
    if (anyDuplicated(selected) || !all(selected %in% names(manifest)) ||
        !all(opts$sample == selected | opts$sample == versions[selected])) stop("Unknown or duplicate sample ID.")
  }
  method <- method_key(repo, opts$holdout)
  keyfile <- file.path(opts$results, "analysis.key")
  if (file.exists(keyfile)) {
    saved <- readLines(keyfile)
    if (!identical(saved, method) && !identical(saved, method_key(repo, opts$holdout, TRUE)))
      stop("Different model code or chromosome split. Choose a new --results directory.")
    method <- saved
  } else {
    staged <- tempfile(tmpdir = opts$results)
    writeLines(method, staged)
    if (!file.rename(staged, keyfile)) stop("Cannot publish analysis.key")
  }
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  check <- processx::run(rscript, c(fit, "--check"), wd = repo, stdout = "", stderr = "2>&1",
                         error_on_status = FALSE)
  if (check$status != 0L) return(check$status)
  message(sprintf("%d epigenomes; jobs=%d, cores per E-step=%d; holdout=%s",
                  length(selected), opts$jobs, opts$cores, paste(opts$holdout, collapse = ",")))
  start_fit <- function(id) {
    x <- manifest[[id]]
    version <- versions[[id]]
    input <- file.path(opts$data, version)
    paths <- file.path(input, paste0(version, "_", x$chr, "_binary.txt.gz"))
    actual <- unname(tools::md5sum(paths))
    bad <- which(is.na(actual))
    if (length(bad)) stop("Missing or unreadable input: ", paths[bad[1L]])
    if (!identical(actual, x$hash)) stop("Input MD5 mismatch.")
    key <- sha256(paste0(method, version, paste0(x$hash, collapse = "")))
    out <- file.path(opts$results, version)
    dir.create(out, showWarnings = FALSE)
    saved <- file.path(out, "run.key")
    if (file.exists(saved) && !identical(readLines(saved), key)) stop("Checkpoint differs. Choose a new --results directory.")
    if (file.exists(saved) && file.exists(file.path(out, "summary.tsv"))) return(NULL)
    processx::process$new(flock, c("-n", "-F", file.path(out, ".fit.lock"), rscript, fit,
                                   input, out, key, opts$cores, paste(opts$holdout, collapse = ",")),
                          wd = repo, stdout = file.path(out, "fit.log"), stderr = "2>&1", cleanup_tree = TRUE)
  }
  active <- list()
  failures <- 0L
  next_job <- 1L
  while (next_job <= length(selected) || length(active)) {
    while (next_job <= length(selected) && length(active) < opts$jobs) {
      id <- selected[next_job]
      next_job <- next_job + 1L
      job <- tryCatch(start_fit(id), error = identity)
      if (inherits(job, "error")) {
        failures <- failures + 1L
        message(id, " FAILED: ", conditionMessage(job))
      } else if (is.null(job)) {
        message(id, " already completed")
      } else {
        active[[id]] <- job
      }
    }
    for (id in names(active)) {
      job <- active[[id]]
      if (job$is_alive()) next
      summary_file <- file.path(opts$results, versions[[id]], "summary.tsv")
      if (job$get_exit_status() == 0L && file.exists(summary_file)) {
        message(id, " ", read.delim(summary_file)$status)
      } else {
        failures <- failures + 1L
        message(id, " FAILED: see ", file.path(dirname(summary_file), "fit.log"))
      }
      active[[id]] <- NULL
    }
    if (length(active)) Sys.sleep(0.25)
  }
  tables <- file.path(opts$results, versions, "summary.tsv")
  tables <- tables[file.exists(tables)]
  if (length(tables)) {
    staged <- tempfile(tmpdir = opts$results)
    # Keep original numeric formatting from the per-sample files.
    summaries <- lapply(tables, readLines)
    writeLines(c(summaries[[1]][1], unlist(lapply(summaries, "[", -1L), use.names = FALSE)), staged)
    if (!file.rename(staged, file.path(opts$results, "summary.tsv"))) stop("Cannot publish summary.tsv")
  }
  message(sprintf("%d/414 results, %d selected jobs failed.", length(tables), failures))
  as.integer(failures > 0L)
}

main <- function(args) {
  if ("--help" %in% args || "-h" %in% args) {
    cat("Rscript code/Real_data_analysis/epiatlas18/run.R [--jobs 4] [--cores 4]\n",
        "  [--sample ID ...] [--holdout chr3 chr11 chr19] [--data DIR] [--results DIR]\n", sep = "")
    return(0L)
  }
  script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), winslash = "/")
  repo <- dirname(dirname(dirname(dirname(script))))
  locked <- identical(args[1L], "--batch-locked")
  if (locked) args <- args[-1L]
  opts <- parse_options(args, repo)
  dir.create(opts$results, recursive = TRUE, showWarnings = FALSE)
  opts$results <- normalizePath(opts$results, winslash = "/", mustWork = TRUE)
  opts$data <- normalizePath(opts$data, winslash = "/", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  flock <- unname(Sys.which("flock"))
  if (!nzchar(flock)) stop("This launcher uses Linux flock to protect batch and sample checkpoints.")
  if (locked) return(run_batch(repo, opts, file.path(dirname(script), "fit_sample.R"), rscript, flock))
  # flock survives disconnects and releases automatically on exit. Use the same
  # lock files as earlier runs. Keep relative CLI paths relative to the caller.
  result <- processx::run(flock, c("-n", "-E", "73", "-F", file.path(opts$results, ".batch.lock"),
                                   rscript, script, "--batch-locked", args),
                          stdout = "", stderr = "2>&1", error_on_status = FALSE)
  if (result$status == 73L) message("Another batch owns this results directory.")
  result$status
}

if (sys.nframe() == 0L) quit(status = main(commandArgs(trailingOnly = TRUE)))
