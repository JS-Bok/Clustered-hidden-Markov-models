# Run from the CHMMs project root. Each chromosome is one sequence.
source("code/Functions/Roadmap_preprocessing.R")
source("code/Functions/EM_MPLE.R")

data_dir <- "data/roadmap_e007_50state"
binary_dir <- file.path(data_dir, "ready", "binary")
chromosomes <- paste0("chr", c(1:22, "X", "Y", "M"))
binary_files <- file.path(binary_dir, paste0("E007_", chromosomes, "_binary.txt"))
cached <- file.exists(binary_files) | file.exists(paste0(binary_files, ".gz"))

# Cache complete chromosome files before initialization, independently of the number of states.
if (!all(cached)) {
  dir.create(binary_dir, recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile("E007-binary-", tmpdir = dirname(binary_dir))
  message("Binarizing E007 and saving missing chromosomes in ", binary_dir)
  tryCatch({
    generated <- roadmap_binarize(file.path(data_dir, "raw", "align"), sample = "E007",
                                  out_dir = staging)$files
    if (!setequal(names(generated), chromosomes))
      stop("Expected all 25 E007 chromosomes from binarization.")
    # Both directories are on the same filesystem, so incomplete files are never published.
    from <- unname(generated[chromosomes[!cached]])
    to <- binary_files[!cached]
    moved <- file.rename(from, to)
    if (!all(moved | file.exists(to))) stop("Could not save the E007 binary files in ", binary_dir)
  }, finally = unlink(staging, recursive = TRUE))
} else {
  message("Reusing the E007 binary files in ", binary_dir)
}

start <- chromhmm_initialize(binary_dir, n_states = 25L, sample = "E007")
A_initial <- start$A
ready <- list(
  y      = start$y,
  sample = "E007",
  genome = "hg19",
  marks  = colnames(start$y[[1L]]),
  n_bins = vapply(start$y, nrow, integer(1))
)

Estep_parallel_core <- 1L  # Maximum number of chromosomes processed concurrently in each E-step.
Roadmap_MLE  <- do.call(EM_MLE, c(start, list(Estep_parallel_core = Estep_parallel_core)))
Roadmap_MPLE <- EM_MPLE(start$y, dist_class = start$dist_class,
                        initial_hmm = Roadmap_MLE, Estep_parallel_core = Estep_parallel_core)

# Keep observations in the ready-data file and save the fitted models once.
Roadmap_MLE$observation <- NULL
Roadmap_MPLE$observation <- NULL
Roadmap_MLE$BIC <- BICscore(ready$y, Roadmap_MLE$transition, "mvbern",
                            Roadmap_MLE$par, iLH = Roadmap_MLE$LH)
models <- list(HMM = Roadmap_MLE, CHMM = Roadmap_MPLE)
groups <- lapply(models, function(model) cf(model$transition)$index)
Roadmap_summary <- data.frame(model = names(models), states = nrow(A_initial),
                              distinct_rows = lengths(groups), lambda = c(0, Roadmap_MPLE$Lambda),
                              loglik = unname(vapply(models, "[[", numeric(1), "LH")),
                              BIC = unname(vapply(models, "[[", numeric(1), "BIC")))
Roadmap_provenance <- list(type = "public_refit", fit = "EM_MLE / EM_MPLE",
                           sample = ready$sample, genome = ready$genome, bins = sum(ready$n_bins),
                           marks = ready$marks, initial_prior = "ChromHMM information initialization for the first E-step",
                           fitted_groups = groups)
save(Roadmap_MLE, Roadmap_MPLE, Roadmap_summary, Roadmap_provenance,
     file = "results/Roadmap_E007_analysis.Rdata")
print(Roadmap_summary, row.names = FALSE)
