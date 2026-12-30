# Fit HMM -> CHMM for 75 LCL donors, H3K27ac + H3K4me1, all 200 bp bins.
# The original input reader must keep its 225-track checks and fallback path.
source("code/Real_data_analysis/zou_lcl75/bic_chmm.R")
read_three_marks <- load_input
environment(read_three_marks) <- list2env(list(dest=dest,d=d),parent=environment(load_input))
out_dir <- "results/zou_lcl75_ac_me1"
dest <- file.path(out_dir,"hmm")
orders <- c(40L,60L,80L,100L)
d <- 150L

project_chromosome <- function(s) {
  # Little-endian bits 151 and 152 in byte 19 belong to H3K4me3.
  stopifnot(is.raw(s$patterns), nrow(s$patterns)==29L)
  p <- s$patterns[1:19,,drop=FALSE]
  p[19L,] <- as.raw(bitwAnd(as.integer(p[19L,]),63L))
  # map_patterns returns the first matching column. Re-index before computing
  # runs: different three-mark patterns can now form a single run or background.
  first <- map_patterns(p,p)
  keep <- which(first==seq_along(first))
  index <- match(first,keep)
  patterns <- p[,keep,drop=FALSE]
  bg <- index[s$background]
  stopifnot(!anyNA(index), identical(patterns[,index,drop=FALSE],p),
            length(bg)==1L, all(patterns[,bg]==as.raw(0L)))
  list(patterns=patterns,ids=index[s$ids],background=bg)
}

two_mark_input <- function(original) {
  donors <- sub("_H3K27AC$","",original$features[1:75])
  stopifnot(length(unique(donors))==75L,
            identical(original$features,paste0(rep(donors,3L),"_",
                      rep(c("H3K27AC","H3K4ME1","H3K4ME3"),each=75L))))
  seqs <- lapply(original$sequences,project_chromosome)
  freq <- repeated_positive(seqs,d)
  npos <- sum(vapply(seqs,function(s) sum(s$ids!=s$background),integer(1)))
  stopifnot(npos==3052664L,nrow(freq$ranked)==1150L,sum(freq$ranked$bins)==124023L)
  now("H3K27ac + H3K4me1:",npos,"positive bins,",freq$runs,"positive runs of length >=2,",
      sum(freq$ranked$bins),"run bins,",nrow(freq$ranked),"patterns.")
  list(sequences=seqs,features=original$features[seq_len(d)],ranked=freq$ranked,
       runs=freq$runs,hash=original$hash)
}

# Record the same convergence diagnostics as the sensitivity analysis. Only
# reuse its grid logger, never its Newton replacement or its EM tolerance.
two_mark_grid <- function(y,dist_class,initial_hmm,parallel_core) {
  diagnostics <- new.env(parent=globalenv())
  source(file.path(here,"bic_refit.R"),local=diagnostics)
  diagnostics$em_tol <- em_mple_control$tol
  update <- mple_transition
  body(update) <- bquote({
    value <- .(body(update))
    record_admm(ADMM_step, er < e1_pri && es < e1_dual, er/e1_pri, es/e1_dual)
    value
  })
  folder <- file.path(out_dir,paste0("M",nrow(initial_hmm$transition)))
  diagnostics$refit_grid(y,dist_class,initial_hmm,parallel_core,folder,update)
}

# Bind HMM checkpoints and CHMM outputs to the same source, projection and
# shared estimators. No dependency on fitted models from the 225-track runs.
two_mark_key <- function(x,mode) {
  extra <- c(file.path(here,c("bic_two_marks.R","bic_chmm.R","bic_refit.R","fit.R")),
             "code/Functions/EM_MPLE.R")
  digests <- unname(tools::md5sum(extra))
  stopifnot(!anyNA(digests))
  if (!file.exists(file.path(dest,"analysis.key"))) {
    if (length(list.files(out_dir,pattern="^M[0-9]+$")) ||
        length(list.files(dest,pattern="^M[0-9]+$")))
      stop("Missing two-mark analysis key. Existing results left intact.")
    if (mode=="check") return(invisible(NULL))
  }
  check_key(c(x$hash,paste(digests,extra)),create=mode=="prepare")
}

two_mark_check <- function(x,y) {
  for (m in orders) {
    init <- seed_model(x$sequences,x$features,x$ranked,m)
    stopifnot(init$bins==n_bins,init$positive_bins==3052664L,init$n_positive_seeds==m-1L)
    now("M",m,"background +",m-1L,"patterns covering",init$selected_run_bins,"run bins.")
    if (file.exists(file.path(dirname(hmm_path(m)),"summary.tsv"))) read_hmm(m)
  }
  # Same one-step engine check as the HMM sweep, on the projected data.
  init <- seed_model(x$sequences,x$features,x$ranked,2L)
  h <- EM_MLE(y,A=init$A,parameter=init$parameter,dist_class="mvbern",
              parallel_core=threads,max_step=1L)
  em_check_transition(h$transition)
  stopifnot(is.finite(h$LH),is.finite(BICscore(y,h$transition,"mvbern",h$par,iLH=h$LH)))
  now("Verified",length(y),"chromosomes,",n_bins,"bins x",d,"tracks and",threads,"threads.")
}

two_mark_fit <- function(x,y,m) {
  if (!file.exists(file.path(dirname(hmm_path(m)),"summary.tsv"))) fit_order(x,y,m)
  # A private binding keeps the shared EM_MPLE and other batches unchanged.
  run <- fit_chmm
  environment(run) <- list2env(list(EM_MPLE=two_mark_grid),parent=environment(fit_chmm))
  run(x,y,m)
}

two_mark_main <- function(args) {
  if (identical(args,"plot")) return(plot_chmm())
  if (!(identical(args,"check") || identical(args,"prepare") ||
        (length(args)==2L && args[1L]=="fit" && args[2L] %in% as.character(orders))))
    stop("Use bic.sh two-marks")
  load_chmm()
  stopifnot(em_mle_control$tol==1e-6,em_mle_control$max_step==1000L,
            em_mple_control$tol==1e-5,em_mple_control$max_step==30L,
            identical(em_mple_control$lambda_grid,2^seq(-7.9,-2,0.1)))
  em_compile_packed_cpp(code=paste(readLines(file.path(here,"input.cpp")),collapse="\n"),
                        env=.GlobalEnv)
  x <- two_mark_input(read_three_marks())
  y <- packed_bernoulli_sequences(x$sequences,d)
  stopifnot(attr(y,"bins")==n_bins,length(y)==threads)
  mode <- args[1L]
  if (mode=="prepare") dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  two_mark_key(x,mode)
  if (mode=="fit") return(two_mark_fit(x,y,as.integer(args[2L])))
  two_mark_check(x,y)
  if (mode=="prepare") {
    em_save_table(data.frame(feature=x$features),file.path(out_dir,"features.tsv"))
    em_save_table(x$ranked,file.path(out_dir,"ranked_patterns.tsv"))
  }
}
if (sys.nframe()==0L) two_mark_main(commandArgs(trailingOnly=TRUE))
