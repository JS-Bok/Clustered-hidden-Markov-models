# Run from the CHMMs repository root via run.sh download.
base <- "https://ihec-epigenomes.org/epiatlas/index/post_processed_data/ChromHMM_SUPPL/MERGEDBINARY_BYCELLWITHIMPUTED_EPIATLAS_INCLUDEONLY"
panel <- read.delim("code/Real_data_analysis/epiatlas_cll/cohort.tsv", colClasses = "character")
chrs <- paste0("chr", c(1:22, "X"))
stopifnot(nrow(panel) == 13L, !anyDuplicated(panel$epigenome), !anyDuplicated(panel$donor),
          identical(names(panel), c("epigenome", "donor", chrs)))
root <- "data/epiatlas_cll13"
options(timeout = max(180, getOption("timeout")))
verified <- function(path, checksum) {
  file.exists(path) && identical(unname(tools::md5sum(path)), checksum)
}
fetch <- function(rel, checksum) {
  dest <- file.path(root, rel)
  if (verified(dest, checksum)) return()
  tmp <- tempfile(".download-", tmpdir = dirname(dest))
  on.exit(unlink(tmp))
  for (prior in file.path(c("data/epiatlas_local", "data/epiatlas"), rel)) {
    if (verified(prior, checksum) && file.copy(prior, tmp, overwrite = TRUE)) break
  }
  if (!verified(tmp, checksum)) {
    for (attempt in 1:4) {
      status <- tryCatch(download.file(paste(base, rel, sep = "/"), tmp, mode = "wb",
        method = "libcurl", quiet = TRUE), error = function(e) 1L)
      if (isTRUE(status == 0) && verified(tmp, checksum)) break
      if (attempt == 4L) stop("Download/checksum failure: ", rel)
      Sys.sleep(attempt * 2)
    }
  }
  if (!verified(tmp, checksum) || !file.rename(tmp, dest)) stop("Cannot publish ", dest)
}
for (i in seq_len(nrow(panel))) {
  sid <- panel$epigenome[i]
  dir.create(file.path(root, sid), recursive = TRUE, showWarnings = FALSE)
  for (chr in chrs) fetch(file.path(sid, paste0(sid, "_", chr, "_binary.txt.gz")), panel[[chr]][i])
  message(sprintf("%d/13 %s: 23 checksums verified", i, sid))
}
