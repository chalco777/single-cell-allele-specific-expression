# Recompute descriptive checks from SAVED native outputs. No models/packages fit.
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);dest<-args[2]
con<-file(dest,open="wt")
cols<-c("method","coverage","generator","family","gene_id","saved_row_p","native_p","lr","reference_df","p_from_lr",
        "beta0","beta1","beta2","beta3","sigma2","phi","orientation_weight1","orientation_weight2",
        "loglik","loglik_null","iterations","nobs","nsubj","note","note_null","source_path")
writeLines(paste(cols,collapse=","),con)
scalar<-function(x)if(is.null(x)||!length(x))NA_real_ else as.numeric(x[1])
text<-function(x)if(is.null(x))""else paste(x,collapse=" | ")
for(coverage in c(3,10,30))for(generator in c("DAESC_BB","DAESC_Mix","scDALI","airpart","A","B","C","D","E","F","H","I","J","M","N","O","variance_only","capture_confounded")) {
 for(method in c("daesc_bb_linear","daesc_bb_spline","daesc_mix_linear","daesc_mix_spline")) {
  base<-file.path(root,"simulations/results/v3_calibration/confirmation/baselines",method,paste0("coverage_",coverage),generator,"native")
  paths<-sort(Sys.glob(file.path(base,"family_*",method,"chunk_0000.rds")))
  for(path in paths) {
    obj<-tryCatch(readRDS(path),error=function(e)NULL)
    if(is.null(obj)){cat("UNREADABLE_NATIVE",path,"\n");next}
    family<-as.integer(sub("family_","",basename(dirname(dirname(path)))))
    result<-lapply(obj$rows,function(row){
      n<-row$native;b<-rep(NA_real_,4)
      if(!is.null(n$b))b[seq_len(min(4,length(n$b)))]<-as.numeric(n$b[seq_len(min(4,length(n$b)))])
      df<-if(grepl("spline$",method))3L else 1L
      lr<-2*(scalar(n$llkl)-scalar(n$llkl.null));phase<-rep(NA_real_,2)
      if(!is.null(n$p))phase[seq_len(min(2,length(n$p)))]<-as.numeric(n$p[seq_len(min(2,length(n$p)))])
      data.frame(method,coverage,generator,family,gene_id=as.character(row$gene_id),saved_row_p=scalar(row$pvalue),
        native_p=scalar(n$p.value),lr,reference_df=df,p_from_lr=pchisq(lr,df=df,lower.tail=FALSE),
        beta0=b[1],beta1=b[2],beta2=b[3],beta3=b[4],sigma2=scalar(n$sigma2),phi=scalar(n$phi),
        orientation_weight1=phase[1],orientation_weight2=phase[2],loglik=scalar(n$llkl),loglik_null=scalar(n$llkl.null),
        iterations=scalar(n$iter),nobs=scalar(n$nobs),nsubj=scalar(n$nsubj),note=text(n$note),note_null=text(n$note.null),
        source_path=substring(path,nchar(root)+2),stringsAsFactors=FALSE)
    })
    if(length(result))write.table(do.call(rbind,result),con,sep=",",row.names=FALSE,col.names=FALSE,quote=TRUE,na="")
  }
 }
 cat("NATIVE_AUDIT",coverage,generator,"\n")
}
close(con)
