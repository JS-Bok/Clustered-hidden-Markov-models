# Full three-mark Method 2 sweep. Keep bic_init.R and its signed pilot run intact.
source("code/Real_data_analysis/zou_lcl75/bic_init.R")
orders <- 2:100
out_dir <- "results/zou_lcl75_method2"

# The original driver binds both paths in one environment. Route only new fits
# to this sweep, leaving load_input() and the pilot reader on their old paths.
pilot_driver <- init_driver
init_driver <- function(method) {
  stopifnot(identical(method, "method2"))
  driver <- pilot_driver(method)
  driver$out_dir <- out_dir
  driver$dest <- file.path(out_dir, "hmm")
  driver
}

method2_seed <- function(x, ranked, m) {
  b <- seed_model(x$sequences, x$features, ranked, m)
  stopifnot(b$bins==n_bins, b$n_positive_seeds==m-1L,
            all(b$states$positive_run_bins[-1L]==b$states$all_occurrences[-1L]))
  names(b$states) <- c("state","pattern","ranking_bins","all_occurrences",
                       "exact_from","exact_to_seed","exact_to_unselected")
  b$positive_run_bins <- b$selected_run_bins <- NULL
  b$method <- "method2"
  b
}

# One global frequency ranking. Recompute the soft weights for each M, since
# both the normalizer and the set of exact matches depend on M.
method2_ranking <- function(x, mode) {
  path <- file.path(out_dir, "ranked_patterns.tsv")
  signed <- file.exists(file.path(out_dir, "analysis.key"))
  if (!signed) {
    if (mode=="fit" || length(list.files(out_dir, pattern="^(hmm|M[0-9]+)$")))
      stop("Missing Method 2 key. Existing results left intact.")
    ranked <- frequency_seeds(x$sequences, d, max(orders)-1L)
    if (mode=="prepare") em_save_table(ranked, path)
  }
  if (signed || mode=="prepare") {
    # Bind the input, shared estimation code, pilot functions, this script
    # and the full top-99 table. A resume never depends on the old fits.
    key <- init_key
    environment(key) <- list2env(list(init_root=out_dir), parent=environment(key))
    script <- file.path(here,"bic_method2.R")
    digest <- unname(tools::md5sum(script))
    stopifnot(!is.na(digest))
    key(list(hash=c(x$hash,paste(digest,script))), mode, path)
    ranked <- read.delim(path, colClasses=c("character","numeric"))
  }
  stopifnot(nrow(ranked)==99L, !anyDuplicated(ranked$pattern),
            all(grepl("^[01]{225}$",ranked$pattern)), all(ranked$bins>0),
            identical(order(-ranked$bins,ranked$pattern,method="radix"),1:99),
            sum(ranked$bins[1:79])==472580, sum(ranked$bins)==518512)
  ranked
}

# Publish a complete directory at once. Never carry over locks, logs or partial
# files from other jobs. An interrupted copy can leave a valid HMM by itself.
copy_pilot <- function(from, to, files) {
  parent <- dirname(to)
  dir.create(parent, recursive=TRUE, showWarnings=FALSE)
  tmp <- tempfile(pattern=".pilot-",tmpdir=parent)
  stopifnot(!file.exists(to), dir.create(tmp))
  on.exit(unlink(tmp,recursive=TRUE))
  src <- file.path(from, files)
  stopifnot(all(file.copy(src,tmp)), all(tools::md5sum(src)==tools::md5sum(file.path(tmp,files))))
  if (file.exists(to) || !file.rename(tmp,to)) stop("Cannot import ",to)
}

reuse_pilot <- function(x, ranked, m, mode) {
  name <- paste0("M",m)
  old <- pilot_driver("method2")
  src <- file.path(old$out_dir,name)
  dst <- file.path(out_dir,name)
  hsrc <- dirname(old$hmm_path(m))
  hdst <- file.path(out_dir,"hmm",name)
  if (dir.exists(dst) || dir.exists(hdst)) return(invisible(NULL))
  if (!file.exists(file.path(src,"complete.md5"))) {
    now("No completed Method 2 pilot for",name,"- fit from scratch.")
    return(invisible(NULL))
  }
  seeds <- file.path(init_root,"seeds.rds")
  init_key(x,"check",seeds)
  seed <- readRDS(seeds)$method2[[as.character(m)]]
  init <- readRDS(file.path(hsrc,"initialization.rds"))
  stopifnot(identical(seed,method2_seed(x,ranked,m)), init$method=="method2",
            identical(init$parameter,seed$parameter),
            abs(sum(init$transitions)-(n_bins-threads))<1e-4)
  em_check_transition(init$A)
  h <- old$read_hmm(m)
  files <- c("summary.tsv",paste0("CHMM",m,".rds"),"groups.tsv","row_distances.tsv")
  hashes <- unname(tools::md5sum(file.path(src,files)))
  stopifnot(!anyNA(hashes),identical(readLines(file.path(src,"complete.md5")),paste(hashes,files)))
  fit <- readRDS(file.path(src,files[2L]))
  validate_fit(fit,m)
  summary <- read.delim(file.path(src,"summary.tsv"))
  trace <- read.delim(file.path(src,"lambda.tsv"),quote="",na.strings="")
  stopifnot(fit$Lambda>0,fit$Lambda %in% em_mple_control$lambda_grid,
            abs(h$LH-summary$hmm_loglik)<.001, abs(fit$BIC-summary$chmm_BIC)<.001,
            identical(trace$selected,fit$lambda_trace$selected),sum(trace$selected)==1L,
            abs(trace$lambda[trace$selected]-fit$Lambda)<1e-12,
            identical(trace$admm_unconverged,fit$lambda_trace$admm_unconverged))
  now("Verified Method 2 pilot",name,"G",summary$groups,"BIC",format(fit$BIC,digits=14))
  if (mode=="prepare") {
    copy_pilot(hsrc,hdst,c(basename(old$hmm_path(m)),"summary.tsv","hmm_iterations.tsv",
                          "hmm_progress.rds","initialization.rds","initial_A.tsv",
                          "initial_patterns.tsv","initial_transitions.tsv"))
    copy_pilot(src,dst,c(files,"complete.md5","lambda.tsv"))
    now("Imported",name,"HMM and CHMM. No refit.")
  }
}

method2_main <- function(args) {
  if (identical(args,"plot")) return(plot_chmm())
  if (!(identical(args,"check") || identical(args,"prepare") ||
        (length(args)==2L && args[1L]=="fit" && args[2L] %in% as.character(orders))))
    stop("Use bic.sh method2")
  mode <- args[1L]
  load_chmm()
  stopifnot(em_mle_control$tol==1e-6,em_mle_control$max_step==1000L,
            em_mple_control$tol==1e-5,em_mple_control$max_step==30L,
            identical(em_mple_control$lambda_grid,2^seq(-7.9,-2,0.1)))
  em_compile_packed_cpp(code=paste(readLines(file.path(here,"input.cpp")),collapse="\n"),
                        env=.GlobalEnv)
  x <- load_input()
  y <- packed_bernoulli_sequences(x$sequences,d)
  stopifnot(d==225L,attr(y,"bins")==n_bins,length(y)==threads)
  ranked <- method2_ranking(x,mode)
  if (mode=="fit") {
    m <- as.integer(args[2L])
    return(fit_init(x,y,"method2",m,method2_seed(x,ranked,m)))
  }
  for (m in c(100L,80L)) reuse_pilot(x,ranked,m,mode)
  driver <- init_driver("method2")
  for (m in orders) {
    if (file.exists(file.path(dirname(driver$hmm_path(m)),"summary.tsv"))) driver$read_hmm(m)
  }
  small <- soft_start(x$sequences,method2_seed(x,ranked,2L))
  h <- EM_MLE(y,A=small$A,parameter=small$parameter,dist_class="mvbern",
              parallel_core=threads,max_step=1L)
  em_check_transition(h$transition)
  stopifnot(is.finite(h$LH),is.finite(BICscore(y,h$transition,"mvbern",h$par,iLH=h$LH)))
  now("Verified Method 2 on",length(y),"chromosomes,",n_bins,"bins x",d,"tracks,",threads,"threads.")
}
if (sys.nframe()==0L) method2_main(commandArgs(trailingOnly=TRUE))
