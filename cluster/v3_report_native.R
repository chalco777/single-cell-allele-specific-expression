# Read saved native DAESC objects only. Base R; no model packages loaded or fits.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1]); dest <- args[2]
con <- file(dest,open="wt")
outcomes<-file(paste0(dest,".outcomes.csv"),open="wt")
writeLines("method,benchmark,view,gene_id,pvalue,effect,status,seconds,warnings,error,source_path,input_md5,source_md5,orphan_gene_checkpoint",outcomes)
scalar<-function(x)if(is.null(x)||!length(x))NA_real_ else as.numeric(x[1])
text<-function(x)if(is.null(x))""else paste(x,collapse=" | ")
writeLines("method,benchmark,view,gene_id,parameter,component,value,source_path",con)
emit <- function(method,benchmark,view,gene,parameter,component,value,path) {
  z<-data.frame(method,benchmark,view,gene_id=gene,parameter,component,
                value=as.numeric(value),source_path=substring(path,nchar(root)+2),stringsAsFactors=FALSE)
  write.table(z,con,sep=",",row.names=FALSE,col.names=FALSE,quote=TRUE,na="")
}
exportrow <- function(row,method,benchmark,view,path,prov=NULL,orphan=FALSE) {
  n<-row$native
  effect<-scalar(row$beta)
  if(is.na(effect)&&grepl("linear$",method)&&length(n$b)>=2)effect<-as.numeric(n$b[2])
  note<-if(is.null(row$status))text(row$note)else text(row$status)
  z<-data.frame(method,benchmark,view,gene_id=as.character(row$gene_id),pvalue=scalar(row$pvalue),effect,status=note,
    seconds=scalar(row$seconds),warnings=text(row$warnings),error=text(row$error),source_path=substring(path,nchar(root)+2),
    input_md5=text(prov$input_md5),source_md5=text(prov$source_md5),orphan_gene_checkpoint=orphan,stringsAsFactors=FALSE)
  write.table(z,outcomes,sep=",",row.names=FALSE,col.names=FALSE,quote=TRUE,na="")
  if(is.null(n))return(invisible(NULL))
  for(param in c("b","sigma2","phi","p","p.value","llkl","llkl.null","nobs","nsubj","iter")) {
    value<-n[[param]];if(is.null(value)||!is.numeric(value))next
    component<-names(value);if(is.null(component))component<-as.character(seq_along(value))
    emit(method,benchmark,view,as.character(row$gene_id),param,component,value,path)
  }
  wt<-n$wt
  if(is.matrix(wt)&&is.numeric(wt)) {
    rn<-rownames(wt);if(is.null(rn))rn<-as.character(seq_len(nrow(wt)))
    cn<-colnames(wt);if(is.null(cn))cn<-as.character(seq_len(ncol(wt)))
    for(j in seq_len(ncol(wt)))emit(method,benchmark,view,as.character(row$gene_id),"wt",paste(rn,cn[j],sep=":"),wt[,j],path)
  }
}
for (view in c("full","training","heldout","reads_half","reads_quarter")) {
  base<-file.path(root,"benchmarks/results/cuomo_pseudotime")
  if(view!="full")base<-file.path(base,"sensitivity",view)
  for(method in c("daesc_bb_linear","daesc_bb_spline","daesc_mix_linear","daesc_mix_spline")) {
    seen<-character()
    paths<-Sys.glob(file.path(base,"baselines",method,"native",method,"chunk_*.rds"))
    for(path in sort(paths)) {
      obj<-tryCatch(readRDS(path),error=function(e)NULL)
      if(is.null(obj)){cat("UNREADABLE_NATIVE",path,"\n");next}
      for(row in obj$rows){exportrow(row,method,"pseudotime",view,path,obj$provenance);seen<-c(seen,row$gene_id)}
    }
    if(length(seen)<2707)for(path in sort(Sys.glob(file.path(base,"baselines",method,"native",method,"gene_*.rds")))) {
      gene<-sub("^gene_","",sub("\\.rds$","",basename(path)));if(gene%in%seen)next
      obj<-tryCatch(readRDS(path),error=function(e)NULL)
      if(is.null(obj)||is.null(obj$row)){cat("UNREADABLE_NATIVE",path,"\n");next}
      exportrow(obj$row,method,"pseudotime",view,path,obj$provenance,TRUE);seen<-c(seen,obj$row$gene_id)
    }
  }
}
for(view in c("full","training","heldout","reads_half","reads_quarter")) {
  base<-if(view=="full")file.path(root,"benchmarks/results/cuomo_day0_day3/all")else file.path(root,"benchmarks/results/cuomo_sensitivity",view)
  for(old in c("daesc_bb","daesc_mix")) {
    path<-file.path(base,paste0(old,".rds"));if(!file.exists(path))next
    obj<-tryCatch(readRDS(path),error=function(e)NULL)
    if(is.null(obj)){cat("UNREADABLE_NATIVE",path,"\n");next}
    for(row in obj$results)exportrow(row,paste0(old,"_linear"),"day0_day3",view,path,obj$provenance)
  }
}
close(con)
close(outcomes)
