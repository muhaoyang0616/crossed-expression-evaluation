library(data.table)
p=fread("pred.tsv")[method=="grouped"&dev%in%c("O","R")]
x=dcast(p,task+gene~dev,value.var=c("e","h"),sep="")
y=dcast(fread("observed.tsv")[target%in%c("O","R")],task+gene~target,value.var="y")
setnames(y,c("O","R"),c("yO","yR"))
a=merge(x,y,by=c("task","gene"))
stopifnot(nrow(a)==2000)
fwrite(a,"example.tsv",sep="\t")
