source("model.R");library(matrixStats)
m=fread("samples.tsv",colClasses=c(donor="character"))
take=function(x,g)lapply(x,function(a)if(!is.null(a))a[g,,drop=FALSE])
center=function(x)lapply(x,function(a)if(!is.null(a))sweep(a,2,colMedians(a)))
stats0=function(x){
 a=x$a;b=x$b
 s=rowVars(a);t=if(is.null(b))0 else rowVars(b)
 data.table(gene=rownames(a),e=rowMeans(a)-(if(is.null(b))0 else rowMeans(b)),v=s/ncol(a)+(if(is.null(b))0 else t/ncol(b)),s,t)
}
