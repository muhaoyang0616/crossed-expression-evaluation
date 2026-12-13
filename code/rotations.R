source("common.R")
ids=list(UC=c("GSE16879","GSE38713","GSE9452","GSE13367"),PTC=c("GSE3467","GSE3678","GSE60542","GSE33630"))
allst=readRDS("input/summary.rds")
out=list()
for(tt in names(ids)){
 studies=ids[[tt]]
 dat=allst[studies]
 g=dat[[1]]$O$gene
 stopifnot(length(g)>5000,all(sapply(dat,function(z)all(sapply(z,function(s)identical(s$gene,g))))))
 for(pair in combn(studies,2,simplify=FALSE)){
  xy=lapply(c("O","R"),function(k){
   a=dat[[pair[1]]][[k]];b=dat[[pair[2]]][[k]]
   w=data.table(gene=g,A=a$e,B=b$e,u=a$v,v=b$v,s=a$s+b$s,t=a$t+b$t)
   w[,z:=abs(A*v+B*u)/sqrt(u*v*(u+v))]
   w
  })
  ok=Reduce("&",lapply(xy,function(w)with(w,is.finite(z)&u>0&v>0)))
  print(c(pair,sum(ok)))
  ord=lapply(xy,function(w)w[ok][order(-z,gene),gene])
  for(target0 in setdiff(studies,pair))for(kk in c(100,500,1000,2000,5000))for(i in 1:2){
   genes=head(ord[[i]],kk);idx=match(genes,g)
   stopifnot(!anyNA(idx),length(genes)==kk)
   yt=dat[[target0]];K=yt$O$K[1];L=yt$O$L[1]
   for(j in 1:2){
    w=xy[[j]][idx];stopifnot(all(w$u>0&w$v>0))
    p=with(w,makepred(A,B,u,v,(s+t)/2,s/(2*K)+t/(2*L)))
    for(k in 1:2){
     y0=yt[[k]]$e[idx];p[,y:=rep(y0,8)]
     h=measure(p);h[,projection:=p[,sum(y*e)/sum(e^2),by=method]$V1]
     h[,":="(task=tt,dev1=pair[1],dev2=pair[2],test=target0,size=kk,selection=c("O","R")[i],dev=c("O","R")[j],target=c("O","R")[k],overlap=sum(genes%in%head(ord[[3-i]],kk)))]
     out[[length(out)+1]]=h
    }
   }
  }
 }
}
r=rbindlist(out);stopifnot(nrow(r)==7680,all(is.finite(r$score)))
fwrite(r,"rotations.tsv",sep="\t")
u=dcast(r,task+dev1+dev2+test+size+selection+method+overlap~dev+target,value.var="score")
u[,":="(fixed=R_R-O_R,diagonal=R_R-O_O,other=R_O-O_O)]
fwrite(u,"differences.tsv",sep="\t")
s=u[,.(n=.N,better=sum(fixed<0),median=median(fixed),minimum=min(fixed),maximum=max(fixed),diagBetter=sum(diagonal<0),reversal=sum(fixed*diagonal<0),overlapFraction=mean(overlap/size)),by=.(task,size,selection,method)]
fwrite(s,"rotation_summary.tsv",sep="\t")
print(s[method=="grouped"])
