source("common.R")
p=fread("pred.tsv")
set.seed(61123)
res=boot=delta=list()
for(tt in c("UC","PTC")){
 id0=unique(m[task==tt,id]);obs=readRDS(paste0("input/",id0,".rds"))
 weights=function(x)rmultinom(2000,ncol(x),rep(1,ncol(x)))/ncol(x)
 wa=weights(obs$O$a);wb=if(tt=="UC")weights(obs$O$b) else NULL
 bb=list()
 for(tg in names(obs)){
  obj=obs[[tg]]
  y=stats0(obj)$e
  z=obj$a%*%wa
  if(tt=="UC")z=z-obj$b%*%wb
  for(k in names(obs)){
   d=p[task==tt&dev==k]
   stopifnot(identical(d$gene,rep(rownames(obj$a),8)))
   d[,y:=rep(y,8)]
   h=measure(d)
   h[,projection:=d[,sum(e*y)/sum(e^2),by=method]$V1]
   h[,":="(gap=abs(projection-1),task=tt,dev=k,target=tg)]
   res[[length(res)+1]]=h
   for(mm in if(k=="R"&&tg=="R")c("grouped","equalIVW","rms") else "grouped"){
    a=d[method==mm];ee=abs(z-a$e);proj=drop(crossprod(a$e,z))/sum(a$e^2)
    key=paste0(k,tg,mm)
    bb[[key]]=data.table(iter=1:2000,score=colMeans(2*a$h+40*pmax(ee-a$h,0)),coverage=colMeans(ee<=a$h),gap=abs(1-proj),projection=proj,mae=colMeans(ee))
   }
  }
 }
 boot[[tt]]=rbindlist(bb,idcol="pair")
 for(v in c("score","coverage","gap","projection","mae"))for(key in c("OOgrouped","ORgrouped","CCgrouped","NNgrouped","CRgrouped","RCgrouped","RRequalIVW","RRrms")){
  diff=bb$RRgrouped[[v]]-bb[[key]][[v]]
  delta[[length(delta)+1]]=data.table(task=tt,reference=key,metric=v,lo=quantile(diff,.025),median=median(diff),hi=quantile(diff,.975))
 }
}
r=rbindlist(res);stopifnot(nrow(r)==256,all(is.finite(r$score)))
fwrite(r,"results.tsv",sep="\t");fwrite(rbindlist(boot,idcol="task"),"boot.tsv",sep="\t")
fwrite(rbindlist(delta),"contrasts.tsv",sep="\t")
print(r[method=="grouped" & (dev==target|target=="R"|dev=="R")])
print(r[dev=="R"&target=="R"][order(task,score)])
print(sessionInfo())
