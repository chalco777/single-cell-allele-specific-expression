# Prepared-input runner; package-dependent behavior awaits reproduction.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop("Usage: Rscript run_daesc.R INPUT.rds OUTPUT.rds")
if(!requireNamespace("DAESC",quietly=TRUE)) stop("DAESC missing; no substitute baseline will be run")
d <- readRDS(args[1])
stopifnot(all(c("A","D","subj","x","xnull","feature_id") %in% names(d)))
stopifnot(identical(dim(d$A),dim(d$D)),nrow(d$A)==length(d$subj),ncol(d$A)==length(d$feature_id))
stopifnot(all(is.finite(d$A)),all(is.finite(d$D)),all(d$A>=0),all(d$D>=d$A),all(d$A==floor(d$A)),all(d$D==floor(d$D)))
stopifnot(nrow(d$x)==nrow(d$A),nrow(d$xnull)==nrow(d$A),qr(d$x)$rank==ncol(d$x),qr(d$xnull)$rank==ncol(d$xnull))
set.seed(20261029)
start <- proc.time()[[3]]
results <- lapply(seq_len(ncol(d$A)),function(g) {
  keep <- d$D[,g]>0
  tryCatch(DAESC::daesc(y=d$A[keep,g],n=d$D[keep,g],subj=d$subj[keep],x=d$x[keep,,drop=FALSE],xnull=d$xnull[keep,,drop=FALSE],
    niter=200,niter_laplace=2,num.nodes=3,optim.method="BFGS",converge_tol=1e-8),
    error=function(e) list(error=conditionMessage(e),p.value=NA_real_))
})
names(results) <- d$feature_id
saveRDS(list(method="DAESC",version=as.character(utils::packageVersion("DAESC")),native=results,
             seconds=proc.time()[[3]]-start,session=utils::sessionInfo()),args[2])
