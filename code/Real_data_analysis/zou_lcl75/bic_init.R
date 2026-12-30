# Three-mark LCL initialization comparison. Each (method, M) starts its own HMM.
source("code/Real_data_analysis/zou_lcl75/bic_chmm.R")
init_root <- "results/zou_lcl75_init"
init_methods <- c("method1", "method2")
orders <- c(80L, 100L)

# Pool exact binary patterns across chromosomes before selecting the top k.
# Keep the original feature order for lexicographic tie-breaking, including at k.
frequency_seeds <- function(sequences, d, k) {
  patterns <- do.call(cbind, unname(lapply(sequences, function(s)
    s$patterns[,-s$background,drop=FALSE])))
  count <- unlist(lapply(sequences, function(s)
    tabulate(s$ids, ncol(s$patterns))[-s$background]), use.names=FALSE)
  first <- map_patterns(patterns, patterns)
  keep <- which(first == seq_along(first))
  total <- as.numeric(rowsum(matrix(count), first, reorder=FALSE))
  stopifnot(length(total)==length(keep), length(total)>=k, sum(total)==sum(count))
  take <- which(total >= total[order(-total, method="radix")[k]])
  key <- apply(unpack_bits(patterns[,keep[take],drop=FALSE], d), 2L, paste0, collapse="")
  idx <- order(-total[take], key, method="radix")[seq_len(k)]
  data.frame(pattern=key[idx], bins=total[take[idx]])
}

# Log g_i(y) minus log g_background(y). Only 1 bits of prototype i contribute.
# Evaluate each distinct pattern once per chromosome, with a uniform prior.
pattern_weights <- function(patterns, prototypes) {
  m <- ncol(prototypes)
  d <- nrow(prototypes)
  width <- nrow(patterns)
  stopifnot(width==ceiling(d/8), all(prototypes[,1L]==0L))
  padded <- rbind(prototypes, matrix(0L, width*8L-d, m))
  packed <- matrix(packBits(as.raw(padded)), nrow=width)
  exact <- map_patterns(patterns, packed)
  w <- matrix(0, ncol(patterns), m)
  peak <- numeric(nrow(w))
  for (i in 2:m) {
    bits <- which(prototypes[,i]==1L) - 1L
    hit <- numeric(nrow(w))
    for (j in bits) {
      byte <- as.integer(patterns[j%/%8L+1L,])
      hit <- hit + (bitwAnd(byte, bitwShiftL(1L,j%%8L)) != 0L)
    }
    score <- hit*log(.90/.01) + (length(bits)-hit)*log(.10/.99)
    w[,i] <- score
    peak <- pmax(peak, score)
  }
  w <- exp(w-peak)
  w <- w/rowSums(w)
  # Exact matches (including every background bin) retain their original state.
  ix <- which(!is.na(exact))
  w[ix,] <- 0
  w[cbind(ix,exact[ix])] <- 1
  stopifnot(max(abs(rowSums(w)-1)) < 1e-12)
  w
}

# Sum w_t w_{t+1}^T within a chromosome. Background is exactly state 1, so
# its outgoing and incoming edges can be accumulated without dense products.
weighted_edges <- function(s, prototypes, block=8192L) {
  m <- ncol(prototypes)
  n <- length(s$ids)
  count <- matrix(0,m,m)
  if (n<2L) return(count)
  w <- pattern_weights(s$patterns, prototypes)
  bg <- s$background
  stopifnot(w[bg,1L]==1)
  from <- s$ids[-n]
  to <- s$ids[-1L]
  # The first line includes background -> background. Do not count it twice.
  count[1L,] <- crossprod(tabulate(to[from==bg],nrow(w)),w)
  count[,1L] <- count[,1L] + as.numeric(crossprod(tabulate(from[from!=bg & to==bg],nrow(w)),w))
  pp <- which(from!=bg & to!=bg)
  if (length(pp)) for (start in seq.int(1L,length(pp),by=block)) {
    k <- pp[start:min(start+block-1L,length(pp))]
    count <- count + crossprod(w[from[k],,drop=FALSE], w[to[k],,drop=FALSE])
  }
  stopifnot(abs(sum(count)-(n-1L))<1e-5)
  count
}

soft_start <- function(sequences, seed) {
  m <- nrow(seed$A)
  d <- length(seed$features)
  bits <- vapply(seed$parameter, function(p) {
    stopifnot(all(p$prob %in% c(.90,.01)))
    as.integer(p$prob==.90)
  }, integer(d))
  counts <- matrix(0,m,m)
  for (s in sequences) counts <- counts + weighted_edges(s,bits)
  stopifnot(abs(sum(counts)-(seed$bins-length(sequences)))<1e-4,
            min(counts-seed$transitions)> -1e-5)
  total <- rowSums(counts)
  a <- counts/ifelse(total>0,total,1)
  a[total==0,] <- 1/m
  seed$A <- .98*a + .02/m
  em_check_transition(seed$A)
  seed$transitions <- counts
  seed$states$weighted_outgoing <- total
  seed
}

# Only the seed ranking differs between the two methods. Validate both against
# the coverage counts from the original 225-track panel before launching jobs.
prepare_seeds <- function(x) {
  stopifnot(identical(repeated_positive(x$sequences,d)$ranked,x$ranked))
  ranks <- list(method1=x$ranked, method2=frequency_seeds(x$sequences,d,max(orders)-1L))
  expected <- list(method1=c(389332L,449879L), method2=c(472580L,518512L))
  seeds <- list()
  for (method in init_methods) for (m in orders) {
    b <- seed_model(x$sequences,x$features,ranks[[method]],m)
    hits <- sum(b$states$all_occurrences[-1L])
    stopifnot(b$bins==n_bins, b$positive_bins==3175929L, b$n_positive_seeds==m-1L,
              hits==expected[[method]][match(m,orders)])
    if (method=="method1" && m==100L)
      stopifnot(identical(b$parameter,x$init[["100"]]$parameter))
    if (method=="method2")
      stopifnot(all(b$states$positive_run_bins[-1L]==b$states$all_occurrences[-1L]))
    # seed_model() labels assume run-based ranking and exact-only edge counts.
    names(b$states) <- c("state","pattern","ranking_bins","all_occurrences",
                         "exact_from","exact_to_seed","exact_to_unselected")
    b$positive_run_bins <- b$selected_run_bins <- NULL
    b$method <- method
    seeds[[method]][[as.character(m)]] <- b
    now(method,"M",m,"positive bins matching a seed",hits)
  }
  seeds
}

# The input reader retains its original 225-track paths. Bind only this run's
# signature, HMM checkpoints and CHMM outputs to the new results directory.
init_key <- function(x, mode, seed_path) {
  files <- c(file.path(here,c("bic_init.R","bic_chmm.R","bic_refit.R","fit.R")),
             "code/Functions/EM_MPLE.R",seed_path)
  hashes <- unname(tools::md5sum(files))
  stopifnot(!anyNA(hashes))
  check <- check_key
  environment(check) <- list2env(list(dest=init_root),parent=environment(check))
  check(c(x$hash,paste(hashes,files)),create=mode=="prepare")
}

# Reuse the grid logger only. Keep the public Newton threshold and EM tolerance.
init_grid <- function(y,dist_class,initial_hmm,parallel_core) {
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

init_driver <- function(method) {
  path <- file.path(init_root,method)
  driver <- list2env(list(out_dir=path,dest=file.path(path,"hmm")),parent=environment(fit_order))
  for (name in c("hmm_path","read_hmm","fit_order","fit_chmm","init_grid")) {
    f <- get(name,envir=environment(fit_order))
    environment(f) <- driver
    driver[[name]] <- f
  }
  driver$EM_MPLE <- driver$init_grid
  driver
}

fit_init <- function(x,y,method,m,seed) {
  driver <- init_driver(method)
  folder <- dirname(driver$hmm_path(m))
  stopifnot(seed$method==method,nrow(seed$A)==m,identical(seed$features,x$features))
  now(method,"M",m,"H3K27ac + H3K4me1 + H3K4me3, HMM -> CHMM")
  if (!file.exists(file.path(folder,"summary.tsv"))) {
    dir.create(folder,recursive=TRUE,showWarnings=FALSE)
    path <- file.path(folder,"initialization.rds")
    if (file.exists(path)) {
      init <- readRDS(path)
      stopifnot(identical(init$parameter,seed$parameter),init$method==method,
                abs(sum(init$transitions)-(n_bins-length(y)))<1e-4)
      em_check_transition(init$A)
    } else {
      now("Computing weighted transitions on",length(y),"chromosomes.")
      init <- soft_start(x$sequences,seed)
      em_save_fit(init,path)
    }
    for (name in c("A","transitions")) {
      a <- init[[name]]
      colnames(a) <- paste0("to_",seq_len(m))
      em_save_table(data.frame(from=seq_len(m),a),file.path(folder,paste0("initial_",name,".tsv")))
    }
    now("Initial edges",round(sum(init$transitions)),"median P(to background)",
        median(init$A[-1,1]),"median P(self)",median(diag(init$A)[-1]))
    driver$seed_model <- function(...) init
    driver$fit_order(x,y,m)
  }
  driver$fit_chmm(x,y,m)
}

init_main <- function(args) {
  if (!(identical(args,"check") || identical(args,"prepare") ||
        (length(args)==3L && args[1L]=="fit" && args[2L] %in% init_methods &&
         args[3L] %in% as.character(orders)))) stop("Use bic.sh init")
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
  path <- file.path(init_root,"seeds.rds")
  key <- file.path(init_root,"analysis.key")
  if (!file.exists(key)) {
    if (mode=="fit" || any(dir.exists(file.path(init_root,init_methods))))
      stop("Missing initialization key. Existing fits left intact.")
    seeds <- prepare_seeds(x)
    if (mode=="prepare") em_save_fit(seeds,path)
  }
  if (mode!="check" || file.exists(key)) {
    init_key(x,mode,path)
    seeds <- readRDS(path)
  }
  if (mode=="fit")
    return(fit_init(x,y,args[2L],as.integer(args[3L]),seeds[[args[2L]]][[args[3L]]]))
  for (method in init_methods) for (m in orders) {
    driver <- init_driver(method)
    seed <- seeds[[method]][[as.character(m)]]
    stopifnot(seed$method==method,nrow(seed$A)==m,identical(x$features,seed$features))
    if (file.exists(file.path(dirname(driver$hmm_path(m)),"summary.tsv"))) driver$read_hmm(m)
  }
  # Test the weighting, chromosome boundaries and actual OpenMP engine before fitting.
  small <- seed_model(x$sequences,x$features,x$ranked,2L)
  init <- soft_start(x$sequences,small)
  h <- EM_MLE(y,A=init$A,parameter=init$parameter,dist_class="mvbern",
              parallel_core=threads,max_step=1L)
  em_check_transition(h$transition)
  stopifnot(is.finite(h$LH),is.finite(BICscore(y,h$transition,"mvbern",h$par,iLH=h$LH)))
  now("Verified",length(y),"chromosomes,",n_bins,"bins x",d,"tracks,",threads,"threads.")
}
if (sys.nframe()==0L) init_main(commandArgs(trailingOnly=TRUE))
