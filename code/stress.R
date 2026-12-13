source("common.R")
z=fread("anchors.tsv")
z[,special:=ifelse(task=="UC","GSE16879","GSE3678")]
z[,omit:=dev1!=special&dev2!=special&test!=special]
z[,subset:="All"]
z=rbind(z,copy(z[method=="grouped"])[,subset:="Grouped"])
s=rbindlist(lapply(c(0,.05,.1),function(cut)z[,.(tolerance=cut,n=.N,diagonalFlip=sum(fixed*diagonal<0 & abs(fixed)>cut & abs(diagonal)>cut),anchorFlip=sum(fixed*other<0 & abs(fixed)>cut & abs(other)>cut),retained=sum(omit),retainedFlip=sum(omit&fixed*diagonal<0&abs(fixed)>cut&abs(diagonal)>cut),retainedAnchor=sum(omit&fixed*other<0&abs(fixed)>cut&abs(other)>cut)),by=.(task,subset)]))
print(s);fwrite(s,"stress.tsv",sep="\t")
x=fread("gene_examples.tsv")[dev=="R"]
d=rbindlist(lapply(c(1,.5),function(f)rbindlist(lapply(c(1,.5),function(g)x[,.(devScale=f,targetScale=g,score=mean(2*f*h+40*pmax(abs(g*y-f*e)-f*h,0)),coverage=mean(abs(g*y-f*e)<=f*h),projection=sum(e*f*y*g)/sum((e*f)^2)),by=task]))))
stopifnot(max(abs(d[devScale==1&targetScale==1]$score-2*d[devScale==.5&targetScale==.5]$score))<1e-9)
fwrite(d,"units.tsv",sep="\t")
