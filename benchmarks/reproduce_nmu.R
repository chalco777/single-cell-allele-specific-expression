# Named published Cuomo effect: NMU dynamic ASE and opposite donor orientations.
# Thresholds fixed before fitting: Mix p<1e-6, |slope|>.5, minor orientation >.1.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=2)stop("INPUT.tsv OUTPUT_PREFIX")
suppressPackageStartupMessages(library(DAESC))
d<-read.delim(args[1],check.names=FALSE)
agg<-aggregate(cbind(y,n)~subj,data=d,FUN=sum)
keep<-agg$subj[agg$y/agg$n>=.02&agg$y/agg$n<=.98]
d<-d[d$n>0&d$subj%in%keep,]
set.seed(20261029)
start<-proc.time()[[3]]
bb<-daesc_bb(y=d$y,n=d$n,subj=d$subj,x=cbind(1,d$x),xnull=matrix(1,nrow(d),1),niter=200,niter_laplace=2,num.nodes=3,optim.method="BFGS",converge_tol=1e-8)
mix<-daesc_mix(y=d$y,n=d$n,subj=d$subj,x=cbind(1,d$x),xnull=matrix(1,nrow(d),1),niter=200,niter_laplace=2,num.nodes=3,optim.method="BFGS",converge_tol=1e-8)
pass<-is.finite(mix$p.value)&&mix$p.value<1e-6&&abs(mix$b[2])>.5&&min(mix$p)>.1
saveRDS(list(gene="NMU",bb=bb,mix=mix,ncell=nrow(d),nsubj=length(unique(d$subj)),pass=pass,
  seconds=proc.time()[[3]]-start,session=sessionInfo()),paste0(args[2],".rds"))
write.table(data.frame(gene="NMU",method=c("DAESC-BB","DAESC-Mix"),beta=c(bb$b[2],mix$b[2]),
  pvalue=c(bb$p.value,mix$p.value),note=c(bb$note,mix$note),null_note=c(bb$note.null,mix$note.null),
  cells=nrow(d),line_ids=length(unique(d$subj)),qualitative_reproduction=pass),paste0(args[2],".tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(list(pass=pass,bb=bb[c("b","p.value","note","note.null")],mix=mix[c("b","p.value","p","note","note.null")]))
if(!is.null(warnings()))print(head(warnings(),10))
