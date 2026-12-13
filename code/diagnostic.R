source("common.R")
set.seed(4526)
ids=list(UC=c("GSE16879","GSE38713","GSE9452"),PTC=c("GSE3467","GSE3678","GSE60542"))
writeTab=function(x,f)fwrite(x,paste0(f,".tsv"),sep="\t")
a=fread("results.tsv")[dev%in%c("O","R")&target%in%c("O","R")]
a[,penalty:=score-width]
d=melt(a,id.vars=c("task","method","dev","target"),measure.vars=c("score","width","penalty","gap","mae","coverage"))
t=dcast(d,task+method+variable~dev+target,value.var="value")
t[,":="(development=((R_O-O_O)+(R_R-O_R))/2,assessment=((O_R-O_O)+(R_R-R_O))/2,interaction=R_R-R_O-O_R+O_O,diagonal=R_R-O_O)]
stopifnot(max(abs(t$development+t$assessment-t$diagonal))<1e-10)
writeTab(t,"factorial")
one=function(obj,ix){
 x=obj$a[,ix$a,drop=FALSE];s=rowVars(x)
 if(is.null(obj$b))return(list(e=rowMeans(x),s=s,t=0,v=s/ncol(x)))
 y=obj$b[,ix$b,drop=FALSE];u=rowVars(y)
 list(e=rowMeans(x)-rowMeans(y),s=s,t=u,v=s/ncol(x)+u/ncol(y))
}
stat=function(a,b,y,K,L){
 u=a$v;v=b$v;A=a$e;B=b$e
 pool=(a$s+a$t+b$s+b$t)/2
 future=(a$s+b$s)/(2*K)+(a$t+b$t)/(2*L)
 bins=ceiling(rank(pool,ties.method="first")*5/length(pool))
 tau=pmax(0,ave(((A-B)^2-u-v)/2,bins,FUN=mean))
 w=1/(u+tau);z=1/(v+tau);s=1/(w+z)
 e=(A*w+B*z)*s;h=1.96*sqrt(s+tau+future)
 c(score=mean(2*h+40*pmax(abs(e-y)-h,0)),gap=abs(1-sum(e*y)/sum(e^2)),cover=mean(abs(e-y)<=h))
}
rr=list()
for(tt in names(ids)){
 dat=lapply(ids[[tt]],function(i)readRDS(paste0("input/",i,".rds")))
 K=ncol(dat[[3]]$O$a);L=if(tt=="PTC")K else ncol(dat[[3]]$O$b)
 for(j in 0:1000){
  ix=lapply(dat,function(x)lapply(x$O,function(a)if(!is.null(a))if(j==0)seq_len(ncol(a)) else sample.int(ncol(a),replace=TRUE)))
  out=lapply(c("O","R"),function(k)Map(function(x,i)one(x[[k]],i),dat,ix))
  for(m in 1:2){
   aa=out[[m]]
   for(n in 1:2){
    v=stat(aa[[1]],aa[[2]],out[[n]][[3]]$e,K,L)
    rr[[length(rr)+1]]=c(j,m,n,v)
   }
  }
 }
 z=as.data.table(do.call(rbind,rr));rr=list()
 setnames(z,c("iter","dev","target","score","gap","cover"))
 z[,task:=tt]
 if(tt=="UC")allz=z else allz=rbind(allz,z)
}
stopifnot(all(is.finite(allz$score)))
writeTab(allz,"joint")
k=dcast(melt(allz,id.vars=c("task","iter","dev","target")),task+iter+variable~dev+target)
setnames(k,4:7,c("OO","OR","RO","RR"))
k[,":="(diagonal=RR-OO,common=RR-OR,development=(RR-OR+RO-OO)/2,assessment=(RR-RO+OR-OO)/2)]
u=melt(k,id.vars=c("task","iter","variable"),measure.vars=c("diagonal","common","development","assessment"),variable.name="contrast")
s=u[,.(estimate=value[iter==0],lo=quantile(value[iter>0],.025),hi=quantile(value[iter>0],.975)),by=.(task,variable,contrast)]
writeTab(s,"joint_summary")
print(s)
