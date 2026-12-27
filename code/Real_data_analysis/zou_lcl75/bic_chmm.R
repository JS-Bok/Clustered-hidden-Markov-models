# CHMM order sweep. The completed HMM sweep and its input stay read-only.
source("code/Real_data_analysis/zou_lcl75/bic_fit.R")
out_dir <- "results/zou_lcl75_chmm_bic"

load_chmm <- function() {
  cache <- Sys.getenv("LCL_BIC_CACHE")
  if (nzchar(cache)) options(rcpp.cache.dir=cache)
  suppressMessages(source("code/Functions/EM_MPLE.R", encoding="UTF-8"))
  source(file.path(here, "input.R"))
  source(file.path(here, "fit.R"))
  Sys.unsetenv("LCL_BIC_COLUMNS_OK") # Never rebuild the previous sweep's input.
}

hmm_path <- function(m) file.path(dest, paste0("M",m), paste0("HMM",m,".rds"))

# Bind each order to exactly the same data, EM code and saved HMMs on restart.
check_chmm_key <- function(mode) {
  paths <- c(file.path(dest,"analysis.key"), "code/Functions/EM_MPLE.R",
             file.path(here,c("bic_chmm.R","fit.R")), hmm_path(orders),
             file.path(dirname(hmm_path(orders)),"summary.tsv"))
  hashes <- unname(tools::md5sum(paths))
  if (anyNA(hashes)) stop("Missing CHMM dependency: ",paths[which(is.na(hashes))[1L]])
  key <- paste(hashes,paths)
  path <- file.path(out_dir,"analysis.key")
  if (!file.exists(path)) {
    if (mode=="fit" || length(list.files(out_dir,pattern="^M[0-9]+$")))
      stop("Missing CHMM run key. Existing results left intact.")
    if (mode=="check") return(invisible(NULL))
    em_publish(path, function(f) writeLines(key,f))
  }
  if (!identical(readLines(path),key))
    stop("Input HMM or estimation code changed. Existing CHMM results left intact.")
}

validate_fit <- function(fit,m) {
  stopifnot(all(c("transition","par","LH","dist_class","BIC") %in% names(fit)),
            fit$dist_class=="mvbern", nrow(fit$transition)==m, length(fit$par)==m,
            all(vapply(fit$par,function(p) length(p$prob)==d &&
                all(is.finite(p$prob) & p$prob>=0 & p$prob<=1),TRUE)),
            is.finite(fit$LH), is.finite(fit$BIC))
  em_check_transition(fit$transition)
  g <- length(cf(fit$transition)$index)
  df <- m*d + g*(m-1L)
  stopifnot(abs(-2*fit$LH + df*log(n_bins) - fit$BIC)<1e-4)
}

read_hmm <- function(m) {
  path <- hmm_path(m)
  summary <- file.path(dirname(path),"summary.tsv")
  if (!file.exists(path) || !file.exists(summary)) stop("Missing completed HMM for M=",m)
  s <- read.delim(summary,colClasses="character")
  if (nrow(s)!=1L || !identical(s$model_md5,unname(tools::md5sum(path))))
    stop("HMM checksum mismatch for M=",m)
  h <- readRDS(path)
  validate_fit(h,m)
  if (!isTRUE(tail(h$history$em_ok,1L)) || !identical(s$converged,"TRUE"))
    stop("Unconverged HMM for M=",m,". No automatic refit.")
  stopifnot(as.integer(s$M)==m, as.integer(s$chromosomes)==threads,
            as.integer(s$bins)==n_bins, as.integer(s$features)==d,
            nrow(h$history)==as.integer(s$iterations),
            abs(as.numeric(s$loglik)-h$LH)<0.001, abs(as.numeric(s$BIC)-h$BIC)<0.001)
  h
}

fit_chmm <- function(x,y,m) {
  folder <- file.path(out_dir,paste0("M",m))
  marker <- file.path(folder,"complete.md5")
  model <- file.path(folder,paste0("CHMM",m,".rds"))
  summary <- file.path(folder,"summary.tsv")
  if (file.exists(marker)) stop("Refusing to overwrite completed M=",m)
  dir.create(folder,showWarnings=FALSE,recursive=TRUE)
  h <- read_hmm(m)
  now("CHMM M",m,"from",hmm_path(m),"threads",threads,"PID",Sys.getpid())
  if (file.exists(model)) {
    # A crash may have interrupted output after the selected model was saved.
    fit <- readRDS(model)
    stopifnot(fit$Lambda>0)
  } else {
    fit <- EM_MPLE(y,dist_class="mvbern",initial_hmm=h,parallel_core=threads)
    fit$observation <- NULL
  }
  stopifnot(length(fit$Lambda)==1L,fit$Lambda %in% c(0,em_mple_control$lambda_grid))
  if (fit$Lambda==0) {
    # EM_MPLE returned its starting HMM. There is no penalized score to rank.
    row <- data.frame(states=m,groups=NA_integer_,status="hmm_fallback",lambda=0,
                      chromosomes=length(y),bins=n_bins,features=d,hmm_loglik=h$LH,
                      chmm_loglik=NA_real_,hmm_BIC=h$BIC,chmm_BIC=NA_real_)
    em_publish(summary,function(f) write.table(row,f,sep="\t",quote=FALSE,row.names=FALSE,na=""))
    files <- summary
    now("HMM fallback for M",m,"- CHMM BIC left blank")
  } else {
    validate_fit(fit,m)
    init <- list(A=h$transition,bins=n_bins,features=x$features)
    write_result(h,fit,init,folder,length(y))
    files <- c(summary,model,file.path(folder,c("groups.tsv","row_distances.tsv")))
  }
  hashes <- unname(tools::md5sum(files))
  stopifnot(!anyNA(hashes))
  em_publish(marker,function(f) writeLines(paste(hashes,basename(files)),f))
  now("DONE M",m,"lambda",fit$Lambda)
}

plot_chmm <- function() {
  tab <- read.delim(file.path(out_dir,"bic.tsv"),na.strings="")
  if (!nrow(tab)) return(invisible(NULL))
  ok <- tab$lambda>0
  winner <- if (any(ok)) which.min(tab$chmm_BIC) else integer()
  blue <- "#165876"
  orange <- "#BD4A25"
  gray <- "#798591"
  tmp <- tempfile(tmpdir=out_dir,fileext=".pdf")
  on.exit(unlink(tmp))
  # Keep the legends outside the data area, even when all differences are negative.
  caption <- function(text,labels,colors,symbols) {
    axis(1,at=c(2,seq(10,100,10)))
    title(main=text,line=2.7,cex.main=1.12)
    legend("top",inset=c(0,-0.165),xpd=NA,legend=labels,col=colors,pch=symbols,
           bty="n",cex=.87,horiz=TRUE)
  }
  pdf(tmp,width=9,height=8.2)
  tryCatch({
    par(mfrow=c(2,1),mar=c(2.3,5.6,4.45,1.4),las=1)
    scores <- c(tab$hmm_BIC,tab$chmm_BIC[ok])/1e6
    plot(tab$M,tab$hmm_BIC/1e6,type="p",xlim=range(orders),ylim=range(scores),
         pch=1,cex=.75,col=gray,xlab="",ylab="",xaxt="n")
    mtext("BIC (millions)",side=2,line=4,las=0)
    points(tab$M[ok],tab$chmm_BIC[ok]/1e6,pch=16,cex=.65,col=blue)
    labels <- c("HMM","CHMM")
    if (length(winner)) {
      points(tab$M[winner],tab$chmm_BIC[winner]/1e6,pch=19,cex=1.3,col=orange)
      labels <- c(labels,sprintf("Lowest available CHMM BIC at M = %d",tab$M[winner]))
    }
    caption(sprintf("Zou LCL    |    Completed %d/%d    |    CHMM %d    |    HMM fallback %d",
                    nrow(tab),length(orders),sum(ok),sum(!ok)),labels,c(gray,blue,orange),c(1,16,19))
    par(mar=c(4.5,5.6,4.45,1.4))
    fused <- tab$status=="clustered"
    scale <- if (max(0,abs(tab$delta_vs_hmm[ok]))>=1e5) 1000 else 1
    difference <- tab$delta_vs_hmm/scale
    limits <- range(0,difference[ok])
    if (diff(limits)==0) limits <- c(-1,1)
    plot(NA,xlim=range(orders),ylim=limits,xlab="Number of hidden states (M)",ylab="",xaxt="n")
    caption("Within each M, negative differences favor CHMM",
            c("Shared rows","No shared rows","HMM fallback (axis tick)"),
            c(orange,blue,gray),c(16,16,124))
    label <- if (scale==1000) "CHMM BIC - HMM BIC (thousands)" else "CHMM BIC - HMM BIC"
    mtext(label,side=2,line=4,las=0)
    abline(h=0,col=gray,lty=2)
    if (any(ok)) {
      points(tab$M[ok],difference[ok],col=ifelse(fused[ok],orange,blue),pch=16,cex=.82)
    } else {
      text(mean(range(orders)),0.4,"No positive lambda selected. No CHMM minimum.")
    }
    if (any(!ok)) rug(tab$M[!ok],col=gray,ticksize=.04)
  },finally=dev.off())
  if (!file.rename(tmp,file.path(out_dir,"bic.pdf"))) stop("Cannot publish bic.pdf")
}

chmm_main <- function(args) {
  if (identical(args,"plot")) return(plot_chmm())
  if (!(identical(args,"check") || identical(args,"prepare") ||
        (length(args)==2L && args[1L]=="fit" && args[2L] %in% as.character(orders))))
    stop("Use bic.sh chmm")
  load_chmm()
  x <- load_input()
  check_key(x$hash)
  y <- packed_bernoulli_sequences(x$sequences,d)
  stopifnot(attr(y,"bins")==n_bins, length(y)==threads)
  if (args[1L]=="fit") {
    check_chmm_key("fit")
    fit_chmm(x,y,as.integer(args[2L]))
  } else {
    for (m in orders) {
      h <- read_hmm(m)
      if (m==2L) {
        ll <- mLHf(y,h$transition,"mvbern",h$par,parallel_core=threads)
        stopifnot(is.finite(ll),abs(ll-h$LH)<0.01)
      }
    }
    check_chmm_key(args[1L])
    now("Verified",length(orders),"saved HMMs and M=2 likelihood on",threads,"chromosomes.")
  }
}
if (sys.nframe()==0L) chmm_main(commandArgs(trailingOnly=TRUE))
