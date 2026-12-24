# Run from the CHMMs repository root via run.sh.
here <- "code/Real_data_analysis/zou_lcl75"
data_dir <- "data/zou_lcl75"
result_dir <- "results/zou_lcl75"
models <- c("85","100")
now <- function(...) {cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...,"\n");flush.console()}
folder_for <- function(m) file.path(result_dir,paste0("M",m))

load_code <- function() {
  if (.Machine$sizeof.pointer<8L) stop("Use 64-bit R")
  suppressMessages(source("code/Functions/EM_MPLE.R",encoding="UTF-8"))
  source("code/Real_data_analysis/epiatlas_cll/panels.R",encoding="UTF-8")
  for (name in c("input.R","solvers.R","progress.R","fit.R"))
    source(file.path(here,name),encoding="UTF-8")
  stopifnot(em_mle_control$tol==1e-6,em_mle_control$max_step==1000L,
            em_mple_control$tol==1e-5,em_mple_control$max_step==30L,
            identical(em_mple_control$lambda_grid,2^seq(-7.9,-2,.1)),
            grepl("for (ad in c(1:100))",paste(deparse(body(mple_transition)),collapse=" "),fixed=TRUE))
  now("Project controls: HMM 1000 / 1e-6, CHMM 30 / 1e-5, ADMM 100, 60 lambdas (original early stop)")
}

build_cpp <- function(file) {
  # Local builds for each R process, never an architecture-specific binary in Git.
  old <- Sys.getenv("PKG_CXXFLAGS")
  on.exit(Sys.setenv(PKG_CXXFLAGS=old))
  avx <- file.exists("/proc/cpuinfo") &&
    any(grepl("\\bavx2\\b",readLines("/proc/cpuinfo",warn=FALSE)))
  Sys.setenv(PKG_CXXFLAGS=paste(old,"-O3 -ffp-contract=off",if (avx) "-mavx2" else ""))
  Rcpp::sourceCpp(file.path(here,file),env=.GlobalEnv)
}

# Compare the compact pathway to the original project implementation, including
# a 4096-bin checkpoint boundary, before signalling any PTE96 process.
check_engine <- function(cores) {
  suppressWarnings(test_solve())
  set.seed(47L)
  k <- 4L
  d <- 11L
  a <- matrix(runif(k*k)+.5,k)
  a <- a/rowSums(a)
  p <- matrix(runif(k*d,.15,.85),k)
  pars <- as_parameter(p)
  pi <- stationary_dist(a)
  mask <- matrix(as.raw(sample.int(256L,42L,replace=TRUE)-1L),nrow=2L)
  mask[2,] <- as.raw(as.integer(mask[2,])%%8L)
  seqs <- lapply(seq_len(22L),function(i)
    list(patterns=mask,ids=sample.int(ncol(mask),if (i==1L) 4101L else 15L+i,replace=TRUE)))
  raw <- lapply(seqs,function(s) t(unpack_bits(s$patterns,d))[s$ids,,drop=FALSE])
  pat <- bern_patterns(raw)
  pr <- em_prob_cache(raw,pi,"mvbern",pars,pat)
  orig <- em_expectations(raw,a,pi,pr,pat)
  ll <- mLHf(raw,a,"mvbern",pars,pr,x=pi)
  orig_p <- prob_matrix(em_emission_update(raw,orig,"mvbern",pars,pat))
  z <- lcl_fb(seqs,a,p,as.numeric(pi),cores)
  err <- max(abs(c(ll-z$loglik,orig$V-z$V_sum,orig$start[[1]]-z$U,
                   orig_p-prob_matrix(update_marks(z,pars)))))
  stopifnot(z$threads==cores,err<1e-7)
  now("Original vs compact likelihood/expectations/emissions max error",err,"OpenMP threads",z$threads)
}

signature <- function() {
  files <- c(file.path(here,c("hg19.tsv","tracks.tsv","download.py","input.cpp","input.R",
                              "main.R","solvers.R","fb.cpp","fit.R","progress.R")),
             file.path("code/Real_data_analysis/epiatlas_cll",c("patterns.R","fit.R","panels.R")),
             file.path("code/Functions",c("Auxiliary_Functions.R","EM_MLE.R","EM_MPLE.R",
               "EM_Estep.R","EM_Control.R","EM_Transition.R","Transition_Functions.R",
               "SCAD_Functions.R","EM_FB.cpp")))
  value <- unname(tools::md5sum(files))
  stopifnot(!anyNA(value))
  paste(value,files)
}

check_keys <- function(key,create=FALSE) {
  for (m in models) {
    folder <- folder_for(m)
    path <- file.path(folder,"run.key")
    if (file.exists(path)) {
      if (!identical(readLines(path),key)) stop("Input/code changed, leaving previous results intact: ",path)
    } else {
      if (!create || length(list.files(folder,pattern="[.](tsv|rds)$")))
        stop("Missing run.key for ",folder)
      dir.create(folder,recursive=TRUE,showWarnings=FALSE)
      publish(path,function(f) writeLines(key,f))
    }
  }
}

get_ready <- function(key,create=FALSE) {
  f <- file.path(data_dir,"ready.rds")
  stamp <- file.path(data_dir,"ready.md5")
  if (file.exists(f) && file.exists(stamp) &&
      identical(readLines(stamp),c(unname(tools::md5sum(f)),key))) {
    now("Reading verified packed input",f)
    return(readRDS(f))
  }
  if (!create) stop("Run the preparation step before fitting.")
  build_cpp("input.cpp")
  x <- make_ready(here,data_dir)
  save_fit(x,f)
  publish(stamp,function(path) writeLines(c(unname(tools::md5sum(f)),key),path))
  x
}

main_lcl <- function(args) {
  if (!length(args)||!args[1L]%in%c("check","prepare","fit")) stop("Use run.sh")
  task <- args[1L]
  cores <- 22L
  load_code()
  key <- signature()
  if (task=="check") {
    build_cpp("fb.cpp")
    build_cpp("input.cpp")
    check_engine(cores)
    return(invisible(NULL))
  }
  if (task=="prepare") {
    check_keys(key,create=TRUE)
    x <- get_ready(key,create=TRUE)
    save_table(x$ranked,file.path(data_dir,"ranked_patterns.tsv"))
    for (m in models) write_initial(x$init[[m]],folder_for(m))
    now("Both initializations verified. All bins in chr1-22 will be fitted.")
    return(invisible(NULL))
  }
  if (length(args)!=2L||!args[2L]%in%models) stop("Expected fit 85 or fit 100")
  m <- args[2L]
  folder <- folder_for(m)
  check_keys(key)
  if (file.exists(file.path(folder,"summary.tsv"))) {
    now("Already complete",folder)
    return(invisible(NULL))
  }
  now("Starting LCL75 M",m,"PID",Sys.getpid(),"threads",cores)
  build_cpp("fb.cpp")
  x <- get_ready(key)
  stopifnot(identical(x$init[[m]],readRDS(file.path(folder,"initialization.rds"))))
  fit_lcl(x$sequences,x$init[[m]],cores,folder)
  now("DONE",folder)
}
if (sys.nframe()==0L) main_lcl(commandArgs(trailingOnly=TRUE))
