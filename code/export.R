source("common.R")
d=list()
for(tt in c("UC","PTC")){
 id0=unique(m[task==tt,id]);x=readRDS(paste0("input/",id0,".rds"))
 for(k in names(x)){
  y=stats0(x[[k]])
  d[[length(d)+1]]=data.table(task=tt,target=k,gene=y$gene,y=y$e)
 }
}
fwrite(rbindlist(d),"observed.tsv",sep="\t")
