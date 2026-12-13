source("common.R")
path=commandArgs(TRUE)[1]
ids=c("GSE16879","GSE38713","GSE9452","GSE13367","GSE3467","GSE3678","GSE60542","GSE33630")
dat=setNames(lapply(ids,function(i){
 obj=readRDS(file.path(path,paste0(i,".rds")))
 lapply(obj[c("O","R")],function(x){
  st=stats0(x);st[,":="(K=ncol(x$a),L=if(is.null(x$b))ncol(x$a) else ncol(x$b))]
  setorder(st,gene);st
 })
}),ids)
saveRDS(dat,"input/summary.rds")
