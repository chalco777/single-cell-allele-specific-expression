# Requires prepared metadata/formulas whose context-only LRT has been audited.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop("Usage: Rscript run_airpart.R INPUT.rds OUTPUT.rds")
if(!requireNamespace("airpart",quietly=TRUE)) stop("airpart missing; no substitute baseline will be run")
d <- readRDS(args[1])
if(!isTRUE(d$tested_null_verified)) stop("First verify installed airpart LRT tests context conditional on donor/nuisance terms")
stopifnot(all(c("sce","fusion_formula","ratio_formula") %in% names(d)))
set.seed(20261029)
start <- proc.time()[[3]]
sce <- airpart::preprocess(d$sce)
sce <- airpart::geneCluster(sce,G=1:4,plot=FALSE)
clusters <- sort(unique(SummarizedExperiment::rowData(sce)$cluster))
native <- lapply(clusters,function(cl) {
  sub <- airpart::fusedLasso(sce,formula=d$fusion_formula,model="binomial",genecluster=cl,niter=2,ncores=1)
  sub <- airpart::consensusPart(sub)
  airpart::allelicRatio(sub,formula=d$ratio_formula,DAItest=TRUE)
})
saveRDS(list(method="airpart",version=as.character(utils::packageVersion("airpart")),native=native,
             seconds=proc.time()[[3]]-start,session=utils::sessionInfo()),args[2])
