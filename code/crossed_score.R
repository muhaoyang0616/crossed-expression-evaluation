# Rscript crossed_score.R example.tsv report.tsv
# Four vectors per gene: original/reprocessed forecast (centre, half width)
# and original/reprocessed target observed contrast. All in matched units.
library(data.table)
args=commandArgs(TRUE)
stopifnot(length(args)==2)
a=fread(args[1],colClasses=list(character=c("task","gene")))
stopifnot(nrow(a)>0,!anyDuplicated(a[,.(task,gene)]),!anyNA(a[,.(task,gene)]))
for(k in c("eO","hO","eR","hR","yO","yR"))stopifnot(is.numeric(a[[k]]),all(is.finite(a[[k]])))
stopifnot(min(a$hO,a$hR)>0)
S=function(e,h,y)mean(2*h+40*pmax(abs(e-y)-h,0))
b=a[,.(n=.N,OO=S(eO,hO,yO),OR=S(eO,hO,yR),RO=S(eR,hR,yO),RR=S(eR,hR,yR)),by=task]
b[,":="(both=RR-OO,fixedO=RO-OO,fixedR=RR-OR,development=(RR-OR+RO-OO)/2,assessment=(RR-RO+OR-OO)/2,interaction=RR-RO-OR+OO)]
b[,":="(reversal=both*fixedR<0,dependent=fixedO*fixedR<0)]
stopifnot(max(abs(b$both-b$development-b$assessment))<1e-8)
fwrite(b,args[2],sep="\t")
