# Ordinary HMM order sweep for the LCL panel. Invoke through bic.sh.
here <- "code/Real_data_analysis/zou_lcl75"
data_dir <- "data/zou_lcl75"
dest <- "results/zou_lcl75_bic"
threads <- 22L
orders <- 2:100
n_bins <- 14405156L
d <- 225L
now <- function(...) { cat(format(Sys.time(), "%F %T"), ..., "\n"); flush.console() }

load_mle <- function() {
  cache <- Sys.getenv("LCL_BIC_CACHE")
  if (nzchar(cache)) options(rcpp.cache.dir = cache)
  suppressMessages(source("code/Functions/EM_MLE.R"))
  source(file.path(here, "input.R"))
  stopifnot(em_mle_control$max_step == 1000L, em_mle_control$tol == 1e-6)
  # Compile from text so that Rcpp never writes next to a tracked C++ file.
  em_compile_packed_cpp(code = paste(readLines(file.path(here, "input.cpp")), collapse = "\n"),
                        env = .GlobalEnv)
}

# Only the packed data depend on the old run. Its model/code signature is
# intentionally NOT the key for this sweep. Never write to the old run.
load_input <- function() {
  old <- file.path(data_dir, "ready.rds")
  if (file.exists(old)) {
    manifest <- readLines(file.path(data_dir, "ready.md5"), warn = FALSE)
    files <- file.path(here, c("hg19.tsv", "tracks.tsv"))
    stopifnot(length(manifest) >= 3L,
              all(paste(unname(tools::md5sum(files)), files) %in% manifest))
    path <- old
    hash <- manifest[1L]
  } else {
    # The caller verifies the SHA-256 of all 225 .bits files before a rebuild.
    path <- file.path(dest, "ready.rds")
    if (!file.exists(path)) {
      if (Sys.getenv("LCL_BIC_COLUMNS_OK") != "1") stop("Run bic.sh check to prepare the input.")
      now("Rebuilding a separate packed input from verified binary columns.")
      em_save_fit(make_ready(here, data_dir), path)
      em_publish(paste0(path, ".md5"), function(f) writeLines(unname(tools::md5sum(path)), f))
    }
    hash <- readLines(paste0(path, ".md5"), warn = FALSE)
  }
  if (!identical(hash, unname(tools::md5sum(path)))) stop("Packed input checksum mismatch: ", path)
  x <- readRDS(path)
  chrom <- read.delim(file.path(here, "hg19.tsv"))
  features <- read.delim(file.path(here, "tracks.tsv"), colClasses = "character")$feature
  stopifnot(identical(names(x$sequences), paste0("chr", 1:22)),
            identical(x$features, features), length(features) == d,
            all(vapply(x$sequences, function(z) length(z$ids), 0L) == chrom$bins),
            all(vapply(x$sequences, function(z) ncol(z$patterns), 0L) == chrom$patterns),
            sum(chrom$bins) == n_bins, x$runs == 20730, nrow(x$ranked) == 921L,
            sum(x$ranked$bins) == 54699)
  x$hash <- hash
  x
}

# Reject cross-version resumes even if both runs used the same value of M.
check_key <- function(hash, create = FALSE) {
  paths <- c(file.path(here, c("hg19.tsv", "tracks.tsv", "input.R", "input.cpp", "bic_fit.R")),
             file.path("code/Functions", c("EM_MLE.R", "EM_Control.R", "EM_Estep.R",
                  "PackedBernoulli.R", "PackedBernoulli_FB.cpp", "EM_Transition.R",
                  "Auxiliary_Functions.R", "Transition_Functions.R", "SCAD_Functions.R", "EM_FB.cpp")))
  digests <- unname(tools::md5sum(paths))
  stopifnot(!anyNA(digests))
  key <- c(paste("input", hash), paste(digests, paths))
  path <- file.path(dest, "analysis.key")
  if (!file.exists(path)) {
    if (!create || length(list.files(dest, pattern = "^M[0-9]+$")))
      stop("Missing BIC run key. Existing fits left intact.")
    em_publish(path, function(f) writeLines(key, f))
  }
  if (!identical(readLines(path), key))
    stop("Input or estimation code changed. Existing BIC results left intact.")
}

preflight <- function(x, y) {
  freq <- repeated_positive(x$sequences, d)
  stopifnot(identical(freq$ranked, x$ranked), freq$runs == x$runs)
  for (m in c(85L,100L)) {
    init <- seed_model(x$sequences, x$features, x$ranked, m)
    old <- x$init[[as.character(m)]]
    stopifnot(identical(init$A, old$A), identical(init$parameter, old$parameter),
              init$bins == n_bins, init$positive_bins == 3175929L)
  }
  # A real one-step smoke test exercises the boundary case M=2, likelihood,
  # Newton update and the native OpenMP team before any prior jobs are stopped.
  init <- seed_model(x$sequences, x$features, x$ranked, 2L)
  h <- EM_MLE(y, A=init$A, parameter=init$parameter, dist_class="mvbern",
              parallel_core=threads, max_step=1L)
  em_check_transition(h$transition)
  stopifnot(is.finite(h$LH), is.finite(BICscore(y,h$transition,"mvbern",h$par,iLH=h$LH)))
  now("Verified all 22 chromosomes,", n_bins, "bins x", d, "tracks and", threads, "threads.")
}

# This batch reports convergence and can resume an incomplete order without
# adding history or file I/O to the shared EM_MLE. Each call does one EM step.
# The packed data reuse the last likelihood calculation in the next E-step.
bic_iterations <- function(y, init, folder) {
  progress <- file.path(folder, "hmm_progress.rds")
  trace <- file.path(folder, "hmm_iterations.tsv")
  n <- em_sample_size(y, "mvbern")
  limit <- em_mle_control$max_step
  tol <- em_mle_control$tol
  a <- init$A
  p <- init$parameter
  history <- NULL
  elapsed <- NULL
  it <- 0L
  if (file.exists(progress)) {
    h <- readRDS(progress)
    a <- h$transition
    p <- h$par
    history <- h$history
    it <- nrow(history)
    elapsed <- h$time
    em_check_transition(a)
    stopifnot(identical(dim(a),dim(init$A)), length(p)==nrow(a), h$dist_class=="mvbern",
              is.finite(h$LH), is.data.frame(history), it>=1L, it<=limit,
              identical(history$iteration,seq_len(it)), history$scaled_loglik[it]==h$LH/n)
    em_save_table(history, trace)
    now("Resuming M", nrow(a), "after iteration", it)
    if (isTRUE(history$em_ok[it]) || it==limit) return(h)
  }
  for (i in seq.int(it+1L,limit)) {
    h <- EM_MLE(y, A=a, parameter=p, dist_class="mvbern", parallel_core=threads, max_step=1L)
    h$observation <- NULL
    a <- h$transition
    p <- h$par
    em_check_transition(a)
    ll <- h$LH/n
    stopifnot(is.finite(ll))
    delta <- if (i==1L) NA_real_ else em_relative_change(history$scaled_loglik[i-1L],ll)
    ok <- !is.na(delta) && delta<=tol
    history <- rbind(history, data.frame(index=0L, iteration=i, scaled_loglik=ll,
                        objective=ll, relative_change=delta, em_ok=ok))
    elapsed <- if (is.null(elapsed)) h$time else elapsed+h$time
    h$time <- elapsed
    h$history <- history
    em_save_fit(h, progress)
    em_save_table(history, trace)
    now("M",nrow(a),"iteration",i,"relative change",delta,"converged",ok)
    if (ok) break
  }
  h
}

fit_order <- function(x, y, m) {
  stopifnot(length(m)==1L, m %in% orders, attr(y,"bins")==n_bins, length(y)==threads)
  folder <- file.path(dest, paste0("M",m))
  path <- file.path(folder, paste0("HMM",m,".rds"))
  summary_path <- file.path(folder, "summary.tsv")
  dir.create(folder, showWarnings=FALSE, recursive=TRUE)
  if (file.exists(summary_path)) stop("Refusing to overwrite a completed order: ", m)
  now("Ordinary HMM", m, "threads", threads, "PID", Sys.getpid())
  init <- seed_model(x$sequences, x$features, x$ranked, m)
  stopifnot(init$bins == n_bins, init$n_positive_seeds == m-1L)
  if (!file.exists(path)) {
    em_save_table(init$states, file.path(folder, "initial_patterns.tsv"))
    h <- bic_iterations(y, init, folder)
    h$BIC <- BICscore(y,h$transition,"mvbern",h$par,iLH=h$LH)
  } else {
    # The model was published after the last iteration but before its summary.
    h <- readRDS(path)
  }
  em_check_transition(h$transition)
  last <- tail(h$history,1L)
  it <- nrow(h$history)
  g <- length(cf(h$transition)$index)
  df <- m*d + g*(m-1L)
  stopifnot(h$dist_class=="mvbern", nrow(h$transition)==m, length(h$par)==m,
            all(vapply(h$par, function(p) length(p$prob)==d &&
                       all(is.finite(p$prob) & p$prob>=0 & p$prob<=1), TRUE)),
            is.finite(h$LH), is.finite(h$BIC), abs(-2*h$LH + df*log(n_bins) - h$BIC)<1e-4,
            it>=2L, it<=em_mle_control$max_step, identical(h$history$iteration,seq_len(it)),
            abs(last$scaled_loglik*n_bins - h$LH)<0.01,
            isTRUE(last$em_ok) || it==em_mle_control$max_step)
  if (!file.exists(path)) em_save_fit(h,path)
  result <- data.frame(M=m,chromosomes=length(y),bins=n_bins,features=d,
                       iterations=it,converged=isTRUE(last$em_ok),relative_change=last$relative_change,
                       loglik=h$LH,df=df,BIC=h$BIC,distinct_rows=g,
                       model_md5=unname(tools::md5sum(path)))
  em_save_table(result,summary_path)
  now("DONE M",m,"iterations",it,"converged",last$em_ok,"BIC",format(h$BIC,digits=14))
  invisible(result)
}

plot_bic <- function() {
  tab <- read.delim(file.path(dest,"bic.tsv"))
  ok <- tab$converged %in% TRUE & is.finite(tab$BIC)
  if (!any(ok)) return(invisible(NULL))
  winner <- which.min(ifelse(ok, tab$BIC, Inf))
  tmp <- tempfile(tmpdir=dest,fileext=".pdf")
  on.exit(unlink(tmp))
  pdf(tmp,width=8.8,height=5.5)
  tryCatch({
    par(mar=c(4.5,5,3.2,1.5),las=1)
    plot(tab$M,tab$BIC/1e6,type="n",xlim=range(orders),xlab="Number of hidden states",
         ylab="",main=sprintf("Zou LCL    |    Ordinary HMM    |    %d/99 converged",sum(ok)))
    mtext("BIC (millions)", side=2, line=3.5,las=0)
    lines(tab$M,ifelse(ok,tab$BIC/1e6,NA_real_),col="#195974",lwd=1.5)
    points(tab$M[ok],tab$BIC[ok]/1e6,pch=16,cex=.55,col="#195974")
    points(tab$M[!ok],tab$BIC[!ok]/1e6,pch=4,col="#777777")
    points(tab$M[winner],tab$BIC[winner]/1e6,pch=19,col="#C95328",cex=1.3)
    legend("topright",sprintf("Lowest converged BIC at M = %d",tab$M[winner]),
           pch=19,col="#C95328",bty="n")
  },finally=dev.off())
  if (!file.rename(tmp,file.path(dest,"bic.pdf"))) stop("Cannot publish bic.pdf")
}

bic_main <- function(args) {
  if (identical(args,"plot")) return(plot_bic())
  if (!(identical(args,"check") || identical(args,"prepare") ||
        (length(args)==2L && args[1L]=="fit" && args[2L] %in% as.character(orders))))
    stop("Use bic.sh")
  load_mle()
  x <- load_input()
  y <- packed_bernoulli_sequences(x$sequences,d)
  if (args[1L] %in% c("prepare","check")) {
    preflight(x,y)
    if (args[1L]=="prepare" || file.exists(file.path(dest,"analysis.key")))
      check_key(x$hash,create=args[1L]=="prepare")
  } else {
    check_key(x$hash)
    fit_order(x,y,as.integer(args[2L]))
  }
}
if (sys.nframe()==0L) bic_main(commandArgs(trailingOnly=TRUE))
