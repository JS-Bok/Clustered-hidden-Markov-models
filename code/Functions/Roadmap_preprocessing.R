# Run from the CHMMs root, or point this option to the bundled resource folder.
.roadmap_tools <- function() {
  path <- getOption("chmms.chromhmm_dir", "code/Functions/chromhmm110")
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  jar <- file.path(path, "ChromHMM_parallel.jar")
  sha <- "e1bed32813dd3721608760204a3bf489bc48fe3b28b6e9f2698a40057dfa08d3"
  if (!identical(digest::digest(file = jar, algo = "sha256"), sha))
    stop("Expected the pinned Roadmap ChromHMM 1.10 JAR.")
  list(path = path, jar = jar)
}

.roadmap_java <- function() {
  selected <- getOption("chmms.java", Sys.getenv("CHMMS_JAVA"))
  if (nzchar(selected)) {
    if (!file.exists(selected)) stop("Java executable does not exist: ", selected)
    return(normalizePath(selected, winslash = "/"))
  }
  win <- .Platform$OS.type == "windows"
  home <- Sys.getenv("JAVA_HOME")
  candidates <- c(if (nzchar(home)) file.path(home, "bin", if (win) "java.exe" else "java"),
                  unname(Sys.which("java")))
  if (win) {
    roots <- unique(c(Sys.getenv("ProgramFiles"), dirname(R.home())))
    candidates <- c(candidates, rev(Sys.glob(file.path(roots, "MATLAB/R*/sys/java/jre/win64/jre/bin/java.exe"))))
  }
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (!length(candidates)) stop("Set JAVA_HOME or options(chmms.java = '/path/to/java'). Java 8+ is required.")
  normalizePath(candidates[1L], winslash = "/")
}

.roadmap_run <- function(args, heap_gb, log) {
  if (length(heap_gb) != 1L || !is.finite(heap_gb) || heap_gb <= 0) stop("Invalid Java heap size.")
  flags <- c(sprintf("-Xmx%.0fm", ceiling(1024 * heap_gb)), "-XX:+UseSerialGC",
             "-Djava.awt.headless=true", "-Dfile.encoding=UTF-8")
  status <- system2(.roadmap_java(), vapply(c(flags, args), shQuote, ""), stdout = log, stderr = log)
  output <- readLines(log, warn = FALSE)
  if (status != 0L || any(grepl("^(Exception|java[.].*Exception|Usage:)", output)))
    stop("ChromHMM failed: ", paste(tail(output, 8L), collapse = "\n"))
  alerts <- grep("^WARNING", output, value = TRUE)
  if (length(alerts)) warning(paste(unique(alerts), collapse = "\n"), call. = FALSE)
}

.roadmap_headers <- function(dir, sample = NULL) {
  files <- list.files(dir, pattern = "_binary[.]txt([.]gz)?$", full.names = TRUE)
  header <- function(f) {
    con <- if (endsWith(f, ".gz")) gzfile(f, "rt") else file(f, "rt")
    on.exit(close(con))
    lines <- readLines(con, n = 2L, warn = FALSE)
    if (length(lines) != 2L) stop("Incomplete binary header in ", f)
    strsplit(lines, "[[:space:]]+")
  }
  meta <- lapply(files, header)
  if (!length(files) || any(vapply(meta, function(h) length(h[[1]]) != 2L, logical(1))))
    stop("Expected ChromHMM binary files with sample and chromosome in the first line.")
  samples <- vapply(meta, function(h) h[[1]][1L], "")
  if (is.null(sample)) {
    if (length(unique(samples)) != 1L) stop("Specify sample for a directory with several epigenomes.")
    sample <- samples[1L]
  }
  keep <- which(samples == sample)
  if (!length(keep)) stop("No binary sequences for ", sample)
  files <- files[keep]
  meta <- meta[keep]
  chrom <- vapply(meta, function(h) h[[1]][2L], "")
  marks <- meta[[1L]][[2L]]
  if (anyDuplicated(chrom) || !length(marks) || anyDuplicated(marks) ||
      !all(vapply(meta, function(h) identical(h[[2L]], marks), logical(1))))
    stop("Expected distinct chromosomes with identical ordered mark columns.")
  rank <- match(chrom, paste0("chr", c(1:22, "X", "Y", "M")))
  ord <- order(is.na(rank), ifelse(is.na(rank), 0L, rank), chrom)
  list(dir = normalizePath(dir, winslash = "/"), files = stats::setNames(files[ord], chrom[ord]),
       sample = sample, marks = marks)
}

# Consolidated Roadmap single-end alignments: SAMPLE-MARK.tagAlign.gz and SAMPLE-Input.tagAlign.gz.
# marks selects a subset; control can be a common mark name or a mark-named vector.
roadmap_binarize <- function(align_dir, sample, out_dir = tempfile("roadmap-binary-"),
                            marks = NULL, control = "Input", chrom_sizes = NULL,
                            bin_bp = 200L, shift_bp = 100L, heap_gb = 7) {
  tools <- .roadmap_tools()
  if (is.null(chrom_sizes)) chrom_sizes <- file.path(tools$path, "hg19.txt")
  chrom_sizes <- normalizePath(chrom_sizes, winslash = "/", mustWork = TRUE)
  align_dir <- normalizePath(align_dir, winslash = "/", mustWork = TRUE)
  if (length(sample) != 1L || is.na(sample) || !grepl("^[[:alnum:]_.-]+$", sample)) stop("Invalid sample ID.")
  if (length(bin_bp)!=1L || !is.finite(bin_bp) || bin_bp < 1 || bin_bp != as.integer(bin_bp) ||
      length(shift_bp)!=1L || !is.finite(shift_bp) || shift_bp < 0 || shift_bp != as.integer(shift_bp))
    stop("bin_bp must be a positive integer and shift_bp a nonnegative integer.")
  reads <- list.files(align_dir, pattern = "[.]tagAlign([.]gz)?$")
  prefix <- paste0(sample, "-")
  reads <- reads[startsWith(reads, prefix)]
  track <- sub("[.]tagAlign([.]gz)?$", "", substring(reads, nchar(prefix) + 1L))
  if (anyDuplicated(track)) stop("Multiple alignment files for the same track.")
  names(reads) <- track
  if (is.null(marks)) marks <- setdiff(track, c("Input", "DNaseControl", unname(control)))
  if (!length(marks) || anyNA(marks) || anyDuplicated(marks) || any(!marks %in% track) ||
      any(grepl("[[:space:]]", marks))) stop("Invalid or missing assay tracks for ", sample)
  if (is.null(control) || !length(control)) stop("Specify a matched Input control for Roadmap binarization.")
  if (length(control) == 1L && is.null(names(control))) {
    control <- rep(control, length(marks))
  } else {
    if (is.null(names(control)) || anyDuplicated(names(control)) || any(!marks %in% names(control)))
      stop("Supply one common control or a named control per mark.")
    control <- unname(control[marks])
  }
  if (anyNA(control) || any(!control %in% track) || any(marks %in% control))
    stop("Assays and control tracks must exist and be distinct.")
  if (file.exists(out_dir)) stop("Choose a new output directory: ", out_dir)
  parent <- normalizePath(dirname(out_dir), winslash = "/", mustWork = TRUE)
  tmp <- tempfile("roadmap-stage-", tmpdir = parent)
  if (!dir.create(tmp)) stop("Cannot create output staging directory.")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dest <- file.path(tmp, "binary")
  dir.create(dest)
  table <- file.path(tmp, "cell_mark.tsv")
  writeLines(paste(sample, marks, reads[marks], reads[control], sep = "\t"), table)
  .roadmap_run(c("-jar", tools$jar, "BinarizeBed", "-b", bin_bp, "-n", shift_bp,
                 "-c", align_dir, chrom_sizes, align_dir, table, dest),
               heap_gb, file.path(tmp,"binarize.log"))
  info <- .roadmap_headers(dest, sample)
  if (!setequal(info$marks, marks)) stop("ChromHMM produced a different set of marks.")
  if (file.exists(out_dir) || !file.rename(dest, out_dir)) stop("Cannot publish ", out_dir)
  info$dir <- normalizePath(out_dir, winslash = "/")
  info$files <- stats::setNames(file.path(info$dir, basename(info$files)), names(info$files))
  info$bin_bp <- as.integer(bin_bp)
  class(info) <- "roadmap_binary"
  info
}

# Accept the first function's result or a folder of downloaded ChromHMM binary files.
# Return named arguments for do.call(EM_MLE, ...) or do.call(EM_MPLE, ...).
chromhmm_initialize <- function(binary, n_states, sample = NULL, bin_bp = 200L, heap_gb = 5) {
  tools <- .roadmap_tools()
  if (length(n_states)!=1L || !is.finite(n_states) || n_states < 2L || n_states != as.integer(n_states))
    stop("n_states must be an integer of at least 2.")
  if (inherits(binary, "roadmap_binary")) {
    if (!is.null(sample) && !identical(binary$sample, sample)) stop("Different sample in binary input.")
    sample <- binary$sample
    bin_bp <- binary$bin_bp
    binary <- binary$dir
  }
  if (length(bin_bp)!=1L || !is.finite(bin_bp) || bin_bp < 1 || bin_bp != as.integer(bin_bp))
    stop("bin_bp must be a positive integer.")
  info <- .roadmap_headers(binary, sample)
  work <- tempfile("chromhmm-init-")
  if (!dir.create(work)) stop("Cannot create initialization directory.")
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  input_list <- file.path(work, "files.txt")
  writeLines(basename(info$files), input_list)
  .roadmap_run(c("-cp", paste(tools$jar, tools$path, sep = .Platform$path.sep),
                 "ExportInformation", info$dir, work, input_list, n_states, bin_bp),
               heap_gb, file.path(work, "initialize.log"))
  table_path <- file.path(work, "information.tsv")
  if (!file.exists(table_path)) stop("ChromHMM produced no initial parameters; check the binary input and state count.")
  rows <- strsplit(readLines(table_path, warn = FALSE, encoding = "UTF-8"), "\t", fixed = TRUE)
  labels <- vapply(rows, `[[`, "", 1L)
  expected <- c("mark", "pi", rep(c("transition","emission"), n_states))
  if (!identical(labels, expected) || !identical(rows[[1L]][-1L], info$marks))
    stop("Inconsistent ChromHMM initialization headers.")
  values <- function(row) as.numeric(row[-1L])
  pi <- values(rows[[2L]])
  A <- t(vapply(rows[seq(3L,length(rows),2L)], values, numeric(n_states)))
  parameter <- lapply(rows[seq(4L,length(rows),2L)], function(row) {
    p <- values(row)
    if (length(p)!=length(info$marks) || any(!is.finite(p) | p < 0 | p > 1)) stop("Invalid emission probabilities.")
    list(prob = stats::setNames(p, info$marks))
  })
  if (length(pi)!=n_states || any(!is.finite(pi) | pi < 0) || abs(sum(pi)-1)>1e-8 ||
      any(!is.finite(A) | A < 0) || any(abs(rowSums(A)-1)>1e-8)) stop("Invalid initial Markov probabilities.")
  y <- lapply(info$files, function(f) {
    input <- f
    if (endsWith(f, ".gz")) {
      # Unpack one sequence at a time, including on older data.table releases.
      input <- tempfile(tmpdir = work)
      on.exit(unlink(input), add = TRUE)
      source <- gzfile(f, "rb")
      tryCatch({
        target <- file(input, "wb")
        tryCatch(repeat {
          chunk <- readBin(source, "raw", 1024L * 1024L)
          if (!length(chunk)) break
          writeBin(chunk, target)
        }, finally = close(target))
      }, finally = close(source))
    }
    tab <- withCallingHandlers(data.table::fread(file = input, sep = "\t", skip = 2L, header = FALSE,
                    colClasses = "integer", nThread = 1L, showProgress = FALSE),
                    warning = function(w) stop(conditionMessage(w), call. = FALSE))
    mat <- as.matrix(tab)
    if (!is.integer(mat) || !nrow(mat) || ncol(mat)!=length(info$marks) ||
        anyNA(mat) || min(mat)<0L || max(mat)>2L) stop("Invalid binary data in ", f)
    colnames(mat) <- info$marks
    mat
  })
  list(y = y, A = A, parameter = parameter, dist_class = "mvbern", initial_pi = pi)
}
