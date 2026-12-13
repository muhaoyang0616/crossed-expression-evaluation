source("common.R")
x=fread("differences.tsv")
z=x[size==1000 & selection=="O"]
z[,label:=fifelse(fixed*other<0,"Anchor-dependent",fifelse(fixed>0,"Higher on both","Lower on both"))]
z[,flip:=fixed*diagonal<0]
fwrite(z,"anchors.tsv",sep="\t")
print(z[method=="grouped",.N,by=.(task,label)])
print(z[,.(change=sum(flip),anchor=sum(fixed*other<0)),by=task])
r=fread("results.tsv")
q=fread("rotations.tsv")[size==1000&selection=="O"&((dev1=="GSE16879"&dev2=="GSE38713"&test=="GSE9452")|(dev1=="GSE3467"&dev2=="GSE3678"&test=="GSE60542"))]
j=merge(r,q,by=c("task","method","dev","target"))
stopifnot(nrow(j)==64,max(abs(j$score.x-j$score.y))<1e-8,nrow(z)==192)
h=fread("joint_summary.tsv")
u=fread("factorial.tsv")[method=="grouped"&variable=="score"]
stopifnot(max(abs(h[variable=="score"&contrast=="diagonal"][order(task)]$estimate-u[order(task)]$diagonal))<1e-8)
p=fread("pred.tsv")[method=="grouped"&dev%in%c("O","R")]
a=merge(p,fread("observed.tsv")[target=="R"],by=c("task","gene"))
a[,inside:=abs(y-e)<=h]
a[,same:=sign(y)==sign(e)]
fwrite(a,"gene_examples.tsv",sep="\t")
print(a[,.(same=sum(same),sameOutside=sum(same&!inside),missLow=sum(y<e-h),missHigh=sum(y>e+h)),by=.(task,dev)])
print(a[,range(c(e,y)),by=task])
print(z[method=="grouped"&flip==TRUE])
print(sessionInfo())
