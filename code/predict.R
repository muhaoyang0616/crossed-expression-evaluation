source("common.R")
res=list()
for(tt in c("UC","PTC")){
 ids=if(tt=="UC")c("GSE16879","GSE38713") else c("GSE3467","GSE3678")
 md=m[task==tt & use==1];K=md[arm=="D",.N];L=md[arm=="C",.N]
 for(k in c("O","R","N","C")){
  ab=lapply(ids,function(i)stats0(readRDS(paste0("input/",i,".rds"))[[k]]))
  a=ab[[1]];b=ab[[2]];stopifnot(identical(a$gene,b$gene),nrow(a)==1000)
  p=makepred(a$e,b$e,a$v,b$v,(a$s+b$s+a$t+b$t)/2,(a$s+b$s)/(2*K)+(a$t+b$t)/(2*L))
  p[,":="(gene=rep(a$gene,8),task=tt,dev=k)]
  res[[paste(tt,k)]]=p
 }
}
z=rbindlist(res);stopifnot(nrow(z)==64000,all(is.finite(z$e+z$h)),all(z$h>0))
fwrite(z,"pred.tsv",sep="\t")
