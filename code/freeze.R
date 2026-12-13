source("common.R")
args=commandArgs(TRUE)
tt=args[1];id=args[2];K=as.integer(args[3]);L=as.integer(args[4])
stopifnot(tt%in%c("UC","PTC"),K>1,L>1,tt=="UC"||K==L)
ids=if(tt=="UC")c("GSE16879","GSE38713") else c("GSE3467","GSE3678")
res=lapply(c("O","R"),function(k){
 ab=lapply(ids,function(i)stats0(readRDS(paste0("input/",i,".rds"))[[k]]))
 a=ab[[1]];b=ab[[2]];stopifnot(identical(a$gene,b$gene),nrow(a)==1000)
 p=makepred(a$e,b$e,a$v,b$v,(a$s+b$s+a$t+b$t)/2,(a$s+b$s)/(2*K)+(a$t+b$t)/(2*L))
 p[,":="(gene=rep(a$gene,8),task=tt,dev=k,study=id,nD=K,nC=L)]
 p
})
z=rbindlist(res);stopifnot(nrow(z)==16000,all(is.finite(z$e+z$h)),all(z$h>0))
fwrite(z,paste0(id,"_forecast.tsv"),sep="\t")
