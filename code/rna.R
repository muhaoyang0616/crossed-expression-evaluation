library(data.table);setDTthreads(2)
source("bounds.R")
set.seed(81135)
ids=c("GSE128682","GSE109142","TCGA-THCA")
S=function(e,h,y)2*h+40*pmax(abs(e-y)-h,0)
results=cert=boots=observed=attrition=list()
for(id in ids){
 p=fread(paste0(id,"_forecast.tsv"))
 K=unique(p$nD);L=unique(p$nC);tt=unique(p$task)
 x=readRDS(file.path("..",tolower(tt),"local",paste0(id,".rds")))
 stopifnot(identical(dimnames(x$T),dimnames(x$L)),identical(dimnames(x$T),dimnames(x$U)),!anyDuplicated(rownames(x$T)),identical(rownames(x$T),names(x$keep)),ncol(x$T)==if(tt=="UC")K+L else K)
 g=p[dev=="O"&method=="grouped",gene];stopifnot(length(g)==1000,!anyDuplicated(g))
 mapped=intersect(g,rownames(x$T));keep=mapped[x$keep[mapped]]
 attrition[[id]]=data.table(study=id,disease=tt,nD=K,nC=L,mapped=length(mapped),retained=length(keep))
 avg=function(a)if(tt=="UC")rowMeans(a[,seq_len(K),drop=F])-rowMeans(a[,K+seq_len(L),drop=F]) else rowMeans(a)
 y=data.table(gene=mapped,passed=mapped%in%keep)
 for(k in c("L","T","U"))y[,(k):=avg(x[[k]][mapped,,drop=FALSE])]
 observed[[id]]=y
 for(panel in c("filtered","all")){
  yy=if(panel=="filtered")y[passed==TRUE] else y
  for(rule in unique(p$method)){
   a=p[dev=="O"&method==rule][match(yy$gene,gene)]
   b=p[dev=="R"&method==rule][match(yy$gene,gene)]
   stopifnot(identical(a$gene,yy$gene),identical(b$gene,yy$gene))
   for(obj in list(a,b))for(k in c("L","T","U")){
    e=obj$e;h=obj$h;u=yy[[k]]
    results[[length(results)+1]]=data.table(study=id,panel,rule,dev=obj$dev[1],target=k,n=length(e),projection=sum(e*u)/sum(e^2),mae=mean(abs(e-u)),direction=mean(e*u>0),width=mean(2*h),coverage=mean(abs(e-u)<=h),score=mean(S(e,h,u)))
   }
   v=bounds(a$e,a$h,b$e,b$h,yy$L,yy$T)
   dU=mean(S(b$e,b$h,yy$U)-S(a$e,a$h,yy$U))
   exc=pmax(0,yy$U-pmax(yy$L,yy$T),pmin(yy$L,yy$T)-yy$U)
   cert[[length(cert)+1]]=cbind(data.table(study=id,panel,rule),v,data.table(DU=dU,nOutside=sum(exc>1e-10),maxExcursion=max(exc),inBounds=dU>=v$boxMin-1e-9&dU<=v$boxMax+1e-9))
   if(panel=="filtered" && rule=="grouped"){
    w=rmultinom(2000,K,rep(1,K))/K
    if(tt=="UC")w=rbind(w,-rmultinom(2000,L,rep(1,L))/L)
    for(k in c("L","T","U")){
     z=x[[k]][yy$gene,,drop=FALSE]%*%w
     delta=colMeans(S(b$e,b$h,z)-S(a$e,a$h,z))
     boots[[length(boots)+1]]=data.table(study=id,target=k,lo=quantile(delta,.025),median=median(delta),hi=quantile(delta,.975))
    }
   }
  }
 }
}
out=list(rna_scores=rbindlist(results),rna_bounds=rbindlist(cert),rna_boot=rbindlist(boots),rna_observed=rbindlist(observed,idcol="study"),rna_counts=rbindlist(attrition))
for(n in names(out))fwrite(out[[n]],paste0(n,".tsv"),sep="\t")
print(out$rna_counts);print(out$rna_scores[panel=="filtered"&target=="T"&rule=="grouped"])
print(out$rna_bounds[panel=="filtered"&rule=="grouped"]);print(out$rna_boot)
print(sessionInfo())
