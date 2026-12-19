# Only these two panels share this driver. The original panels.R, fit.R and
# patterns.R stay unchanged so existing panel signatures remain valid.
source("code/Real_data_analysis/epiatlas_cll/panels.R")

# M90 is based on bin counts in positive runs of length >= 2, plus background.
cll_panels <- list(
  AE69 = list(marks = c("H3K27ac", "H3K4me1"), m = 69L,
              positive = 2378515L, runs = 120473L, selected = 108432L),
  PA30 = list(marks = c("H3K4me3", "H3K27ac"), m = 30L,
              positive = 1721821L, runs = 112276L, selected = 101161L)
)

base_panel_signature <- panel_signature
panel_signature <- function(tag) {
  files <- c(file.path(scripts, "ae69_pa30.R"), "code/Functions/EM_FB.cpp")
  hashes <- unname(tools::md5sum(files))
  stopifnot(!anyNA(hashes))
  c(base_panel_signature(tag), hashes)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  panel_main(args)
  # A cached fit also has to have a valid final summary before the queue advances.
  if (args[1L] == "fit") {
    tag <- args[2L]
    result <- read.delim(file.path(panel_directory(tag), "summary.tsv"))
    fields <- c("states", "chromosomes", "bins", "hmm_BIC", "chmm_BIC")
    stopifnot(nrow(result) == 1L, all(fields %in% names(result)),
              result$states == cll_panels[[tag]]$m,
              result$chromosomes == 23L, result$bins == 15155200L,
              is.finite(result$hmm_BIC), is.finite(result$chmm_BIC))
  }
}
