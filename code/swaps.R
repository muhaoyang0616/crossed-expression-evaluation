library(data.table)
setDTthreads(2)
rs=fread("rna_observed.tsv")[passed==TRUE]
ar=fread("observed.tsv")[target=="R"]
res=list()
S=function(e,h,y)mean(2*h+40*pmax(abs(e-y)-h,0))
for(id in c("GSE128682","GSE109142","TCGA-THCA","GSE9452","GSE60542")){
 tt=if(id%in%c("GSE60542","TCGA-THCA"))"PTC" else "UC"
 arr=id%in%c("GSE9452","GSE60542")
 p=fread(if(arr)"pred.tsv" else paste0(id,"_forecast.tsv"))[task==tt&method=="grouped"]
 q=ar[task==tt]
 for(t in if(arr)"array" else c("rna","common")){
 gs=if(arr)q$gene else rs[study==id,gene]
 y=if(t=="rna")rs[study==id,T] else q$y[match(gs,q$gene)]
 a=p[dev=="O"][match(gs,gene)];b=p[dev=="R"][match(gs,gene)]
 stopifnot(identical(a$gene,b$gene),all(is.finite(y+a$e+b$e)))
 oo=S(a$e,a$h,y);or=S(a$e,b$h,y);ro=S(b$e,a$h,y);rr=S(b$e,b$h,y)
 res[[length(res)+1]]=data.table(study=id,measurement=t,n=length(y),oo,or,ro,rr,
  delta=rr-oo,center=(ro-oo+rr-or)/2,halfwidth=(or-oo+rr-ro)/2,
  interaction=rr-ro-or+oo,widthCost=mean(2*(b$h-a$h)),missCost=rr-oo-mean(2*(b$h-a$h)))
 }
}
r=rbindlist(res);stopifnot(max(abs(r$delta-r$center-r$halfwidth))<1e-10)
fwrite(r,"swaps.tsv",sep="\t")
x=fread("rna_bounds.tsv")[panel=="filtered"]
print(x[,.(n=.N,endpoints=sum(D0*D1>0),common=sum(pathMin*pathMax>0),box=sum(boxMin*boxMax>0),generic=sum(lipMin*lipMax>0),inBox=sum(inBounds),safe=sum(radius>maxExcursion)),by=study])
print(x[,.(rule,D1,boxMin,boxMax,radius,minGenes),by=study])
