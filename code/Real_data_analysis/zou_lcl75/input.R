# Publish only complete files in the LCL result directory.
em_publish <- function(path, write) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  write(tmp)
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
}

em_save_fit <- function(value, path) em_publish(path, function(f) saveRDS(value, f))
em_save_table <- function(value, path) em_publish(path, function(f)
  write.table(value, f, sep = "\t", row.names = FALSE, quote = FALSE))

# Validate a transition matrix before writing it or resuming a saved fit.
em_check_transition <- function(A) {
  stopifnot(is.matrix(A), nrow(A) == ncol(A), all(is.finite(A)), min(A) >= 0,
            max(abs(rowSums(A) - 1)) < 1e-9)
}

# Pack the 225 tracks without representing a 225-bit pattern as an R number.
# The tie break is feature order in tracks.tsv, '0' before '1'.
unpack_bits <- function(p, d) {
  matrix(as.integer(rawToBits(as.raw(p))), nrow=8L*nrow(p))[seq_len(d),,drop=FALSE]
}

repeated_positive <- function(sequences, d) {
  run <- lapply(sequences, function(s) {
    r <- rle(s$ids)
    take <- which(r$values != s$background & r$lengths >= 2L)
    if (!length(take)) return(NULL)
    vals <- r$values[take]
    ix <- unique(vals)
    key <- apply(unpack_bits(s$patterns[,ix,drop=FALSE],d), 2L, paste0, collapse="")
    data.frame(pattern=key[match(vals,ix)], bins=r$lengths[take])
  })
  run <- do.call(rbind,run)
  if (!nrow(run)) stop("No positive runs")
  ii <- unique(run$pattern)
  f <- as.numeric(rowsum(run$bins,match(run$pattern,ii),reorder=TRUE))
  ord <- order(-f,ii,method="radix")
  list(ranked=data.frame(pattern=ii[ord],bins=f[ord]), runs=nrow(run))
}

seed_model <- function(sequences, features, top, m) {
  d <- length(features)
  stopifnot(m>=2L,m<=nrow(top)+1L)
  chosen <- seq_len(m-1L)
  key <- c(strrep("0",d),top$pattern[chosen])
  bins <- c(0,top$bins[chosen])
  bits <- vapply(key,function(x) utf8ToInt(x)-48L,integer(d),USE.NAMES=FALSE)
  width <- as.integer(ceiling(d/8))
  packed <- matrix(packBits(as.raw(rbind(bits,matrix(0L,nrow=width*8L-d,ncol=m)))),
                   nrow=width)
  counts <- matrix(0,m,m)
  occ <- outgoing <- numeric(m)
  for (s in sequences) {
    id <- map_patterns(s$patterns,packed)[s$ids]
    n <- length(id)
    occ <- occ + tabulate(id,m)
    if (n<2L) next
    from <- id[-n]
    to <- id[-1L]
    outgoing <- outgoing + tabulate(from,m)
    # tabulate omits NA pairs. Never connect across a skipped bin.
    counts <- counts + matrix(tabulate(from+m*(to-1L),m*m),m)
  }
  retained <- rowSums(counts)
  A <- counts / pmax(1,retained)
  A[retained==0,] <- 1/m
  A <- .98*A + .02/m
  states <- data.frame(state=seq_len(m),pattern=key,positive_run_bins=bins,
                       all_occurrences=occ,outgoing=outgoing,retained=retained,
                       excluded=outgoing-retained)
  pars <- lapply(seq_len(m),function(i) list(prob=ifelse(bits[,i]==1L,.90,.01)))
  stopifnot(!anyDuplicated(key),all(occ>0),all(A>0),max(abs(rowSums(A)-1))<1e-12)
  n <- sum(vapply(sequences,function(s) length(s$ids),integer(1)))
  list(A=A, parameter=pars, states=states, transitions=counts, features=features,
       positive_run_bins=sum(top$bins), selected_run_bins=sum(bins), n_positive_seeds=m-1L,
       bins=n, positive_bins=n-occ[1L])
}

write_initial <- function(z,folder) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  em_save_fit(z,file.path(folder,"initialization.rds"))
  em_save_table(z$states,file.path(folder,"initial_patterns.tsv"))
  for (name in c("transitions","A")) {
    a <- z[[name]]
    colnames(a) <- paste0("to_",seq_len(ncol(a)))
    em_save_table(data.frame(from=seq_len(nrow(a)),a),
               file.path(folder,paste0("initial_",name,".tsv")))
  }
  now(sprintf("M=%d: background + %d patterns, %d/%d repeated positive bins (%.4f%%), training n=%d",
              nrow(z$A),z$n_positive_seeds,z$selected_run_bins,z$positive_run_bins,
              100*z$selected_run_bins/z$positive_run_bins,z$bins))
}

make_ready <- function(here,data_dir) {
  ref <- read.delim(file.path(here,"hg19.tsv"))
  features <- read.delim(file.path(here,"tracks.tsv"),colClasses="character")$feature
  stopifnot(length(features)==225L,!anyDuplicated(features),nrow(ref)==22L,
            identical(ref$chrom,paste0("chr",seq_len(22))),sum(ref$bins)==14405156)
  paths <- file.path(data_dir,"columns",paste0(features,".bits"))
  offsets <- c(0L,cumsum((ref$bins+7L)%/%8L))
  stopifnot(all(file.size(paths)==tail(offsets,1L)))
  seqs <- lapply(seq_len(nrow(ref)),function(i) {
    s <- read_chromosome(paths,ref$bins[i],offsets[i])
    stopifnot(ncol(s$patterns)==ref$patterns[i],nrow(s$patterns)==29L,
              length(s$ids)==ref$bins[i],s$background>0L)
    now(ref$chrom[i],length(s$ids),"bins,",ncol(s$patterns),"distinct patterns")
    s
  })
  names(seqs) <- ref$chrom
  freq <- repeated_positive(seqs,length(features))
  now("Repeated positive patterns",nrow(freq$ranked),"runs",freq$runs,"bins",sum(freq$ranked$bins))
  init <- lapply(c(85L,100L),function(m) seed_model(seqs,features,freq$ranked,m))
  names(init) <- c("85","100")
  now("Positive bins",init[[1]]$positive_bins,"top 84",init[[1]]$selected_run_bins,
      "top 99",init[[2]]$selected_run_bins)
  stopifnot(nrow(freq$ranked)==921L,freq$runs==20730L,sum(freq$ranked$bins)==54699,
            init[[1]]$positive_bins==3175929,init[[1]]$selected_run_bins==51055,
            init[[2]]$selected_run_bins==51465,
            identical(init[[1]]$states$pattern,head(init[[2]]$states$pattern,85L)))
  list(sequences=seqs,features=features,init=init,ranked=freq$ranked,runs=freq$runs)
}
