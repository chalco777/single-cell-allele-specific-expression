args<-commandArgs(trailingOnly=TRUE)
x<-readRDS(args[1])
rows<-lapply(x$rows,function(r){
  data.frame(gene_id=as.character(r$gene_id),pvalue=as.numeric(r$pvalue),
       effect=if(!is.null(r$beta))as.numeric(r$beta)else NA_real_,
       status=as.character(r$status),seconds=as.numeric(r$seconds),
       warnings=paste(r$warnings,collapse=" | "),
       error=if(is.null(r$error))""else as.character(r$error),stringsAsFactors=FALSE)
})
tab<-do.call(rbind,rows)
tmp<-paste0(args[2],".",Sys.getpid(),".tmp")
write.table(tab,tmp,sep="\t",quote=TRUE,qmethod="double",na="NA",row.names=FALSE)
if(!file.rename(tmp,args[2]))stop("Atomic native export failed")
