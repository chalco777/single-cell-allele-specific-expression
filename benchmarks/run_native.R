# Run author DAESC variants or donor-adjusted airpart on a frozen common input.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)<3)stop("INPUT_DIR OUTPUT_DIR METHOD [CORES] [LIMIT]")
input<-args[1];output<-args[2];method<-args[3]
cores<-if(length(args)>=4)as.integer(args[4])else 4L
limit<-if(length(args)>=5)as.integer(args[5])else .Machine$integer.max
dir.create(output,recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(data.table);library(DAESC);library(airpart);library(SingleCellExperiment);library(smurf)})
source("methods/baselines/airpart_compat.R")
meta<-fread(file.path(input,"cells.tsv"));gene_path<-file.path(input,"genes.tsv")
if(!file.exists(gene_path))gene_path<-file.path(input,"features.tsv")
genes<-fread(gene_path)
if(!"group"%in%names(meta))stop("Missing independent group labels")
A<-as.matrix(read.table(gzfile(file.path(input,"A.tsv.gz")),header=FALSE,sep="\t"))
D<-as.matrix(read.table(gzfile(file.path(input,"D.tsv.gz")),header=FALSE,sep="\t"))
stopifnot(identical(dim(A),dim(D)),ncol(A)==nrow(meta),nrow(A)==nrow(genes))
donor_col<-if("donor"%in%names(meta))"donor"else"donor_id"
gene_col<-if("gene_id"%in%names(genes))"gene_id"else"feature_id"
indices<-seq_len(min(nrow(genes),limit))
if(length(args)>=6){
  selection<-fread(args[6]);indices<-selection$index
  stopifnot(length(indices)>0,!anyDuplicated(indices),all(indices>=1&indices<=nrow(genes)),
    identical(as.character(genes[[gene_col]][indices]),as.character(selection$gene_id)))
}
f<-airpart_context_function()
done_path<-file.path(output,paste0(method,".rds"))
cache_dir<-file.path(output,paste0(method,"_feature_cache"))
dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
# Audit every saved object before launching fits; corrupted objects must not be silently refit.
for(checkpoint in list.files(cache_dir,pattern="\\.rds$",full.names=TRUE)){
  record<-readRDS(checkpoint)
  stopifnot(is.list(record),length(record$gene_id)==1,
    record$gene_id%in%genes[[gene_col]],basename(checkpoint)==paste0(record$gene_id,".rds"),
    is.numeric(record$pvalue),length(record$pvalue)==1,
    is.na(record$pvalue)||(is.finite(record$pvalue)&&record$pvalue>=0&&record$pvalue<=1))
}
one<-function(g){
  checkpoint<-file.path(cache_dir,paste0(genes[[gene_col]][g],".rds"))
  if(file.exists(checkpoint))return(readRDS(checkpoint))
  set.seed(20261030+g)
  keep<-D[g,]>0
  y<-A[g,keep];n<-D[g,keep];group<-meta$group[keep];donor<-factor(meta[[donor_col]][keep])
  began<-proc.time()[[3]];warn<-character()
  result<-tryCatch(withCallingHandlers({
    if(method%in%c("daesc_bb","daesc_mix")){
      fn<-if(method=="daesc_bb")DAESC::daesc_bb else DAESC::daesc_mix
      capture.output(native<-fn(y=y,n=n,subj=donor,x=cbind(1,group),xnull=matrix(1,length(y),1),
        niter=200,niter_laplace=2,num.nodes=3,optim.method="BFGS",converge_tol=1e-8))
      p<-native$p.value;beta<-unname(native$b[2]);note<-paste(native$note,native$note.null,sep=" / ")
    } else if(method=="airpart"){
      sce<-SingleCellExperiment(assays=list(a1=matrix(y,1),a2=matrix(n-y,1)),
        colData=S4Vectors::DataFrame(x=factor(group),donor=donor))
      rownames(sce)<-genes[[gene_col]][g]
      sce<-airpart::preprocess(sce)
      native<-f(sce,formula=ratio~p(x,pen="gflasso")+donor,nogroup=TRUE,DAItest=TRUE)
      p<-as.numeric(rowData(native)$p.value)
      beta<-NA_real_;note<-"Native no-partition donor-adjusted LRT; audited compatibility fixes"
    }else stop("Unknown method")
    list(gene_id=genes[[gene_col]][g],pvalue=as.numeric(p),beta=beta,note=note,native=native)
  },warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),
  error=function(e)list(gene_id=genes[[gene_col]][g],pvalue=NA_real_,beta=NA_real_,note=conditionMessage(e)))
  result$warnings<-unique(warn);result$seconds<-proc.time()[[3]]-began
  result$ncell<-length(y);result$ndonor<-nlevels(donor)
  temporary<-paste0(checkpoint,".",Sys.getpid(),".tmp")
  saveRDS(result,temporary)
  if(!file.rename(temporary,checkpoint))stop("Atomic checkpoint rename failed")
  if(g%%25==0)cat(method,"completed feature",g,"\n")
  result
}
start<-proc.time()[[3]]
results<-parallel::mclapply(indices,one,mc.cores=cores,mc.preschedule=TRUE)
saveRDS(list(method=method,results=results,elapsed_seconds=proc.time()[[3]]-start,session=sessionInfo()),done_path)
tab<-rbindlist(lapply(results,function(x)data.frame(gene_id=x$gene_id,pvalue=x$pvalue,beta=x$beta,
  note=x$note,ncell=x$ncell,ndonor=x$ndonor,seconds=x$seconds,warnings=paste(x$warnings,collapse=" | "))),fill=TRUE)
fwrite(tab,file.path(output,paste0(method,".csv")))
cat(method,"finished",nrow(tab),"features; missing p",sum(!is.finite(tab$pvalue)),"\n")
