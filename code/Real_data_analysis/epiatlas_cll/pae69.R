# Keep panels.R byte-for-byte unchanged: its hash is in every older run.key.
source("code/Real_data_analysis/epiatlas_cll/panels.R")

# Restrict preflight and fitting to this panel. Older results in the original
# checkout may have been produced by a different forward-backward backend.
cll_panels <- list(
  PAE69 = list(marks = c("H3K4me3", "H3K27ac", "H3K4me1"), m = 69L,
               positive = 2534492L, runs = 104111L, selected = 93747L)
)

base_panel_signature <- panel_signature
panel_signature <- function(tag) {
  extra <- c(file.path(scripts, "pae69.R"), "code/Functions/EM_FB.cpp")
  hashes <- unname(tools::md5sum(extra))
  stopifnot(!anyNA(hashes))
  c(base_panel_signature(tag), hashes)
}

if (sys.nframe() == 0L) panel_main(commandArgs(trailingOnly = TRUE))
