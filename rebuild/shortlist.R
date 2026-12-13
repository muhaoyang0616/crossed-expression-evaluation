library(data.table)
library(matrixStats)
setDTthreads(2)
m=fread("samples.tsv")
dir.create("local/input",recursive=TRUE,showWarnings=FALSE)
read_one=function(i)readRDS(file.path("local/full",paste0(i,".rds")))
summary_one=function(id){
 x=read_one(id)$O
 s=rowVars(x$a)/ncol(x$a)
 if(!is.null(x$b))s=s+rowVars(x$b)/ncol(x$b)
 data.table(gene=rownames(x$a),e=rowMeans(x$a)-(if(is.null(x$b))0 else rowMeans(x$b)),v=s)
}
for(tt in c("UC","PTC")){
 ids=if(tt=="UC")c("GSE16879","GSE38713") else c("GSE3467","GSE3678")
 h=merge(summary_one(ids[1]),summary_one(ids[2]),by="gene",suffixes=c("1","2"))
 h=h[is.finite(e1+e2+v1+v2)&v1>0&v2>0]
 h[,z:=abs(e1*v2+e2*v1)/sqrt(v1*v2*(v1+v2))]
 setorder(h,-z,gene)
 g=head(h$gene,1000)
 fwrite(h,paste0("local/",tt,"_ranking.tsv"),sep="\t")
 for(i in unique(m[task==tt,id])){
   x=read_one(i)
   out=lapply(x,function(p)lapply(p,function(a)if(!is.null(a))a[g,,drop=FALSE]))
   saveRDS(out,file.path("local/input",paste0(i,".rds")))
 }
}
