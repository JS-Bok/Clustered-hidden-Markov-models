# Separate driver for the three M90 panels. Never change the PAT61 run key.
source("code/Real_data_analysis/epiatlas_cll/fit.R")

cll_panels <- list(
  PT37  = list(marks=c("H3K4me3","H3K36me3"), m=37L, positive=2420038L, runs=249696L, selected=224743L),
  PTR60 = list(marks=c("H3K4me3","H3K36me3","H3K27me3"), m=60L, positive=4442380L, runs=294394L, selected=265120L),
  PTE96 = list(marks=c("H3K4me3","H3K36me3","H3K4me1"), m=96L, positive=3241098L, runs=210571L, selected=189546L)
)
panel_directory <- function(tag) file.path("results", paste0("epiatlas_cll13_", tag))

panel_cohort <- function() {
  tab <- read.delim(file.path(scripts,"cohort.tsv"), colClasses="character")
  stopifnot(nrow(tab)==13L, !anyDuplicated(tab$epigenome), !anyDuplicated(tab$donor),
            identical(tab$epigenome,sort(tab$epigenome,method="radix")),
            identical(names(tab),c("epigenome","donor",cll_chromosomes)))
  tab
}

panel_inputs <- function(tab, root) {
  files <- lapply(cll_chromosomes, function(chr) {
    id <- tab$epigenome
    paths <- file.path(root,id,paste0(id,"_",chr,"_binary.txt.gz"))
    md5 <- unname(tools::md5sum(paths))
    bad <- which(is.na(md5) | md5 != tab[[chr]])
    if (length(bad)) stop("Missing or corrupt input ",paths[bad[1L]],". Use run.sh download.")
    paths
  })
  setNames(files,cll_chromosomes)
}

read_panel_keys <- function(tab, files, marks) {
  # 13 donors x 2 or 3 bits. 26- and 39-bit integers are exact in a double.
  read_one <- function(path, sid, chr, n) {
    con <- gzfile(path,"rb")
    on.exit(close(con))
    hdr <- strsplit(readLines(con,n=2L,warn=FALSE),"\t",fixed=TRUE)
    stopifnot(identical(hdr[[1L]],c(sid,chr)),length(hdr[[2L]])==6L,!anyDuplicated(hdr[[2L]]))
    idx <- match(marks,hdr[[2L]])
    stopifnot(!anyNA(idx))
    data <- readBin(con,"raw",n=12L*n+1L)
    stopifnot(length(data)==12L*n)
    first <- seq.int(1L,length(data),by=12L)
    key <- integer(n)
    for (j in idx) {
      bit <- as.integer(data[first+2L*(j-1L)])-48L
      stopifnot(all(bit==0L | bit==1L))
      key <- 2L*key+bit
    }
    key
  }
  radix <- 2^length(marks)
  z <- vector("list", length(cll_chromosomes))
  for (i in seq_along(cll_chromosomes)) {
    chr <- cll_chromosomes[i]
    key <- numeric(cll_bins[i])
    for (j in seq_len(nrow(tab))) {
      key <- radix*key + read_one(files[[chr]][j],tab$epigenome[j],chr,cll_bins[i])
    }
    z[[i]] <- key
  }
  setNames(z,cll_chromosomes)
}

panel_signature <- function(tag) {
  files <- c(file.path(scripts,c("cohort.tsv","patterns.R","fit.R","panels.R")),
             sort(list.files("code/Functions","[.]R$",full.names=TRUE),method="radix"))
  hashes <- unname(tools::md5sum(files))
  stopifnot(!anyNA(hashes))
  c(tag,cll_panels[[tag]]$marks,hashes)
}

check_panel_key <- function(tag, create=FALSE) {
  out <- panel_directory(tag)
  key <- file.path(out,"run.key")
  value <- panel_signature(tag)
  if (file.exists(key)) {
    if (!identical(readLines(key),value)) stop("Incompatible checkpoints at ",out)
  } else {
    if (length(list.files(out,pattern="^(HMM|CHMM|lambda_|summary[.])")))
      stop("Checkpoints without run.key at ",out)
    if (create) publish(key,function(tmp) writeLines(value,tmp))
  }
}

# The same pair order and free coordinates as diff_mat(m, m-1), with only
# two nonzeros per row. A dense 96-state D would have 3,950,784,000 entries.
panel_difference <- function(m) {
  pairs <- ordered_pairs_diffmat(m)
  q <- m-1L
  nr <- nrow(pairs)*q
  col_id <- function(side) (rep(pairs[,side],each=q)-1L)*q + rep(seq_len(q),nrow(pairs))
  Matrix::sparseMatrix(i=rep(seq_len(nr),2L),j=c(col_id(1L),col_id(2L)),
                       x=rep(c(1,-1),each=nr),dims=c(nr,m*q))
}

# Scope the sparse products to a copy of the existing transition function.
# Keep base matrix outputs for all matrix-vector products used by ADMM.
panel_transition <- function(fn, states) {
  D <- panel_difference(states)
  Dt <- Matrix::t(D)
  gram <- Dt %*% D
  scope <- new.env(parent=environment(fn))
  scope$diff_mat <- function(m,n) {
    stopifnot(m==states,n==m-1L)
    D
  }
  scope$t <- function(x) if (identical(x,D)) Dt else base::t(x)
  scope[["%*%"]] <- function(x,y) {
    if (identical(x,Dt) && identical(y,D)) return(gram)
    value <- x %*% y
    if (inherits(x,"sparseMatrix") && !inherits(y,"Matrix")) as.matrix(value) else value
  }
  environment(fn) <- scope
  fn
}

fit_panel <- function(y,init,cores,out) {
  # Reuse fit_cll's unchanged MLE, lambda loop, BIC and atomic publications.
  # The local functions below are only visible to this panel's lambda fits.
  mple_transition <- panel_transition(mple_transition,nrow(init$A))
  em_mple_lambda_fit <- em_mple_lambda_fit
  environment(em_mple_lambda_fit) <- environment()
  runner <- fit_cll
  environment(runner) <- environment()
  runner(y,init,cores,out)
}

panel_main <- function(args) {
  if (!length(args) || !args[1L] %in% c("check","init","fit"))
    stop("Use panels.sh check or panels.sh {init|fit} {PT37|PTR60|PTE96} [cores]")
  action <- args[1L]
  root <- Sys.getenv("CLL_DATA_DIR","data/epiatlas_cll13")
  tab <- panel_cohort()
  if (action=="check") {
    invisible(panel_inputs(tab,root))
    for (tag in names(cll_panels)) check_panel_key(tag)
    source("code/Functions/EM_MPLE.R",local=.GlobalEnv)
    if (!requireNamespace("Matrix",quietly=TRUE)) stop("Missing Matrix")
    test <- panel_difference(4L)
    stopifnot(all(as.matrix(test)==diff_mat(4L,3L)))
    message("OK: 299 input checksums, panel keys, R dependencies and difference matrix")
    return(invisible(NULL))
  }
  if (length(args)!=3L || !args[2L] %in% names(cll_panels) ||
      !grepl("^([1-9]|1[0-9]|2[0-3])$",args[3L])) stop("Invalid panel or worker count")
  tag <- args[2L]
  spec <- cll_panels[[tag]]
  cores <- as.integer(args[3L])
  out <- panel_directory(tag)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  check_panel_key(tag,create=TRUE)
  if (file.exists(file.path(out,"summary.tsv"))) {
    message("Already completed: ",out)
    return(invisible(NULL))
  }
  message(sprintf("%s %s PID=%d cores=%d marks=%s",Sys.time(),tag,Sys.getpid(),cores,
                  paste(spec$marks,collapse=",")))
  paths <- panel_inputs(tab,root)
  keys <- read_panel_keys(tab,paths,spec$marks)
  features <- unlist(lapply(tab$epigenome,function(id) paste(id,spec$marks,sep="_")),use.names=FALSE)
  init <- cll_initialization(keys,features)
  stopifnot(length(keys)==23L,identical(names(keys),cll_chromosomes),
            init$bins==15155200,init$positive_bins==spec$positive,
            init$positive_run_bins==spec$runs,init$selected_run_bins==spec$selected,
            init$n_positive_seeds==spec$m-1L,nrow(init$A)==spec$m,
            length(features)==13L*length(spec$marks))
  save_fit(init,file.path(out,"initialization.rds"))
  save_table(init$states,file.path(out,"initial_patterns.tsv"))
  for (nm in c("transitions","A")) {
    a <- init[[nm]]
    colnames(a) <- paste0("to_",seq_len(ncol(a)))
    save_table(data.frame(from=seq_len(nrow(a)),a),file.path(out,paste0("initial_",nm,".tsv")))
  }
  save_table(data.frame(panel=tag,marks=paste(spec$marks,collapse=","),
                        features=length(features),states=spec$m,positive_seeds=init$n_positive_seeds,
                        bins=init$bins,positive_bins=spec$positive,positive_run_bins=spec$runs,
                        selected_run_bins=spec$selected),file.path(out,"panel.tsv"))
  message(sprintf("%s M=%d D=%d training on %d chromosomes, %d bins",tag,spec$m,
                  length(features),length(keys),init$bins))
  if (action=="init") return(invisible(NULL))
  source("code/Functions/EM_MPLE.R",local=.GlobalEnv)
  y <- lapply(keys,unpack_cll,features=features)
  rm(keys)
  gc()
  fit_panel(y,init,cores,out)
  message(sprintf("%s %s done: %s/summary.tsv",Sys.time(),tag,out))
}
if (sys.nframe()==0L) panel_main(commandArgs(trailingOnly=TRUE))
