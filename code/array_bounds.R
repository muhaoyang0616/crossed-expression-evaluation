source("common.R");source("bounds.R")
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
  for(target0 in setdiff(studies,pair))for(kk in 1000)for(i in 1){
   genes=head(ord[[i]],kk);idx=match(genes,g)
   stopifnot(!anyNA(idx),length(genes)==kk)
   yt=dat[[target0]];K=yt$O$K[1];L=yt$O$L[1]
   for(j in 1:2){
    w=xy[[j]][idx];stopifnot(all(w$u>0&w$v>0))
    p=with(w,makepred(A,B,u,v,(s+t)/2,s/(2*K)+t/(2*L)))
    if(j==1){orig=p;next}
    for(rule in unique(p$method)){
     A=orig[method==rule];B=p[method==rule]
     ans=bounds(A$e,A$h,B$e,B$h,yt$O$e[idx],yt$R$e[idx])
     out[[length(out)+1]]=cbind(data.table(task=tt,dev1=pair[1],dev2=pair[2],test=target0,method=rule),ans)
    }
   }
  }
 }
}
z=rbindlist(out)
j=merge(z,fread("anchors.tsv"),by=c("task","dev1","dev2","test","method"))
stopifnot(nrow(j)==192,max(abs(j$D0-j$other)+abs(j$D1-j$fixed))<1e-8)
fwrite(z,"array_bounds.tsv",sep="\t")
print(z[,.(n=.N,endpoints=sum(D0*D1>0),common=sum(pathMin*pathMax>0),exact=sum(boxMin*boxMax>0),generic=sum(lipMin*lipMax>0),fragile=sum(minGenes<=10)),by=task])
print(z[method=="grouped",.(n=.N,endpoints=sum(D0*D1>0),common=sum(pathMin*pathMax>0),exact=sum(boxMin*boxMax>0),generic=sum(lipMin*lipMax>0),fragile=sum(minGenes<=10)),by=task])
