# Native DAESC/airpart, new-path chunks only. No existing baseline outputs are written.
args<-commandArgs(trailingOnly=TRUE)
method<-args[1];chunk<-as.integer(args[2]);variant<-if(length(args)>=3)args[3]else"linear"
input<-if(length(args)>=4)args[4]else"benchmarks/results/cuomo_pseudotime/input"
output<-if(length(args)>=5)args[5]else"benchmarks/results/cuomo_pseudotime/baselines"
suppressPackageStartupMessages({library(data.table);library(DAESC);library(airpart);library(SingleCellExperiment);library(smurf)})
source("methods/baselines/airpart_compat.R")
out<-file.path(output,paste(method,variant,sep="_"));dir.create(out,recursive=TRUE,showWarnings=FALSE)
lock<-file.path(out,paste0("chunk_",chunk,".lockdir"))
if(!dir.create(lock,showWarnings=FALSE))stop("Duplicate output lock; inspect job before removing stale lock")
on.exit<-NULL
tryCatch({
  meta<-fread(file.path(input,"cells.tsv"));genes<-fread(file.path(input,"genes.tsv"))
  prov<-list(input_md5=unname(tools::md5sum(file.path(input,"counts.npz"))),source_md5=unname(tools::md5sum("methods/novel/v3/baseline_native.R")),method=method,variant=variant)
  final<-file.path(out,sprintf("chunk_%04d.rds",chunk))
  indices<-seq.int(chunk*25+1,min(nrow(genes),(chunk+1)*25))
  if(file.exists(final)){
    saved<-readRDS(final);stopifnot(identical(saved$provenance,prov),identical(saved$gene_ids,genes$gene_id[indices]))
  }else{
    A<-as.matrix(read.table(gzfile(file.path(input,"A.tsv.gz")),sep="\t"))
    D<-as.matrix(read.table(gzfile(file.path(input,"D.tsv.gz")),sep="\t"))
    f<-airpart_context_function();results<-list()
    for(g in indices){
      checkpoint<-file.path(out,paste0("gene_",genes$gene_id[g],".rds"))
      if(file.exists(checkpoint)){
        old<-readRDS(checkpoint);stopifnot(identical(old$provenance,prov));results[[length(results)+1]]<-old$row;next
      }
      set.seed(20261101+g);keep<-D[g,]>0;y<-A[g,keep];n<-D[g,keep];donor<-factor(meta$donor[keep]);t<-meta$state[keep]
      warn<-character();began<-proc.time()[[3]]
      row<-tryCatch(withCallingHandlers({
        if(method%in%c("daesc_bb","daesc_mix")){
          X<-if(variant=="spline")cbind(1,splines::ns(t,df=3))else cbind(1,t)
          fn<-if(method=="daesc_bb")DAESC::daesc_bb else DAESC::daesc_mix
          capture.output(native<-fn(y=y,n=n,subj=donor,x=X,xnull=matrix(1,length(y),1),niter=200,niter_laplace=2,num.nodes=3,optim.method="BFGS",converge_tol=1e-8))
          p<-native$p.value;note<-paste(native$note,native$note.null,collapse=" / ")
        }else if(method=="airpart"){
          if(variant!="day")stop("Continuous-spline airpart native LRT has unresolved df/shape support; not silently substituted")
          sce<-SingleCellExperiment(assays=list(a1=matrix(y,1),a2=matrix(n-y,1)),colData=S4Vectors::DataFrame(x=factor(meta$day[keep]),donor=donor))
          rownames(sce)<-genes$gene_id[g];sce<-airpart::preprocess(sce)
          native<-f(sce,formula=ratio~p(x,pen="gflasso")+donor,nogroup=TRUE,DAItest=TRUE)
          p<-as.numeric(rowData(native)$p.value);note<-"Native day-group DAI; coarser than continuous hypothesis"
        }else stop("Unknown method")
        if(length(p)!=1||(!is.na(p)&&(!is.finite(p)||p<0||p>1)))stop("Invalid native p")
        list(gene_id=genes$gene_id[g],pvalue=p,status=note,native=native)
      },warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),
      error=function(e)list(gene_id=genes$gene_id[g],pvalue=NA_real_,status="error",error=conditionMessage(e)))
      row$warnings<-unique(warn);row$seconds<-proc.time()[[3]]-began
      tmp<-paste0(checkpoint,".",Sys.getpid(),".tmp");saveRDS(list(provenance=prov,row=row),tmp);stopifnot(file.rename(tmp,checkpoint))
      results[[length(results)+1]]<-row;cat(method,variant,g,row$status,"\n")
    }
    tmp<-paste0(final,".",Sys.getpid(),".tmp");saveRDS(list(provenance=prov,gene_ids=genes$gene_id[indices],rows=results),tmp);stopifnot(file.rename(tmp,final))
  }
},finally=unlink(lock,recursive=TRUE))
