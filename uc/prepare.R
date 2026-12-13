suppressPackageStartupMessages({library(edgeR); library(org.Hs.eg.db); library(data.table)})
setDTthreads(2)
md=fread('samples.tsv')
for(id0 in c('GSE128682','GSE109142')){
 path=list.files('local',pattern=paste0('^',id0,'_raw_counts.*gz$'),full.names=TRUE)
 raw=read.delim(gzfile(path),row.names=1,check.names=FALSE,quote='"',na.strings=character())
 sel=md[id==id0 & arm!="skip"][order(arm=="control",gsm)]
 stopifnot(setequal(colnames(raw),md[id==id0,label]),!anyDuplicated(sel$label))
 x=as.matrix(raw[,sel$label,drop=FALSE]);colnames(x)=sel$gsm
 stopifnot(all(is.finite(x)),all(x>=0),all(x==floor(x)),all(colSums(x)>0),!anyDuplicated(as.data.frame(t(x))))
 counts=table(sel$arm)
 keep=rowSums(edgeR::cpm(x,log=FALSE)>=1)>=min(counts)
 if(id0=='GSE109142'){
   mp=AnnotationDbi::mapIds(org.Hs.eg.db,keys=rownames(x),column='SYMBOL',keytype='ENTREZID',multiVals='asNA')
   sy=unname(mp[rownames(x)])
 }else sy=rownames(x)
 valid=!is.na(sy)&nzchar(sy)
 use=valid&!duplicated(sy)&!duplicated(sy,fromLast=TRUE)
 ids=sy[use];flag=setNames(keep[use],ids)
 calc=function(method){
  y=calcNormFactors(DGEList(counts=x),method=method)
  mat=cpm(y,log=TRUE,prior.count=2)[use,,drop=FALSE]
  rownames(mat)=ids
  stopifnot(all(is.finite(mat)),!anyDuplicated(rownames(mat)))
  mat
 }
 out=list(T=calc("TMM"),L=calc("none"),U=calc("upperquartile"),keep=flag)
 saveRDS(out,paste0("local/",id0,".rds"))
 print(list(id=id0,n=counts,genes=nrow(x),missing_or_ambiguous=sum(!valid),repeated_symbol_rows=sum(valid&!use),mapped=sum(use),retained=sum(flag),library_range=range(colSums(x))))
}
print(sessionInfo())
