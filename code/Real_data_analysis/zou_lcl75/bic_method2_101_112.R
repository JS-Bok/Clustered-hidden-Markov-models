# The M=2..100 driver is part of its saved analysis.key. Leave that file intact.
source("code/Real_data_analysis/zou_lcl75/bic_method2.R")
orders <- 101:112
out_dir <- "results/zou_lcl75_method2_101_112"

# The old top 99 are insufficient for the new starts. Rank the original packed
# data once, retaining the same tie break, then sign the full top 111 on disk.
extended_ranking <- function(x, mode) {
  path <- file.path(out_dir, "ranked_patterns.tsv")
  signed <- file.exists(file.path(out_dir, "analysis.key"))
  k <- max(orders) - 1L
  if (!signed) {
    if (mode=="fit" || length(list.files(out_dir, pattern="^(hmm|M[0-9]+)$")))
      stop("Missing Method 2 extension key. Existing results left intact.")
    ranked <- frequency_seeds(x$sequences, d, k)
  } else {
    ranked <- read.delim(path, colClasses=c("character","numeric"))
  }
  stopifnot(nrow(ranked)==k, !anyDuplicated(ranked$pattern),
            all(grepl("^[01]{225}$",ranked$pattern)), all(ranked$bins>0),
            identical(order(-ranked$bins,ranked$pattern,method="radix"),seq_len(k)),
            sum(ranked$bins[1:99])==518512, sum(ranked$bins)==540761)
  if (!signed && mode=="prepare") em_save_table(ranked,path)
  if (signed || mode=="prepare") {
    scripts <- file.path(here,c("bic_method2.R","bic_method2_101_112.R"))
    hashes <- unname(tools::md5sum(scripts))
    stopifnot(!anyNA(hashes))
    key <- init_key
    environment(key) <- list2env(list(init_root=out_dir),parent=environment(key))
    key(list(hash=c(x$hash,paste(hashes,scripts))),mode,path)
  }
  ranked
}

# Restrict the adaptations to this invocation of the original Method 2 driver.
# fit_init(), soft_start(), the EM functions and all their controls are unchanged.
extension_main <- function(args) {
  if (identical(args,"plot")) {
    # plot_chmm() normally draws ticks from 2 to 100.
    axis <- function(side, at, ...) graphics::axis(side, at=orders, ...)
    environment(plot_chmm) <- environment()
    return(plot_chmm())
  }
  method2_ranking <- extended_ranking
  reuse_pilot <- function(...) invisible(NULL)  # No M80/M100 fits in this range.
  environment(method2_main) <- environment()
  method2_main(args)
}

if (sys.nframe()==0L) extension_main(commandArgs(trailingOnly=TRUE))
