library(data.table)
dir.create("figures",showWarnings=FALSE)
x=fread("rna_bounds.tsv")[panel=="filtered"]
b=fread("rna_boot.tsv")[target=="T"]
s=fread("swaps.tsv")
ids=unique(x$study)
ink="#19364B";blue="#007D78";red="#B14921";grid="#DBE4E7"
start=function(i,h){
 cairo_pdf(sprintf("figures/Figure%d.pdf",i),width=180/25.4,height=h/25.4,family="Arial",pointsize=10)
 par(fg=ink,col=ink,col.axis=ink,col.lab=ink,las=1,bty="n",mgp=c(2,.5,0),tcl=-.2,xaxs="i",yaxs="i")
}
start(5,125)
par(mfrow=c(1,3),mar=c(2,0,2.8,.65),oma=c(3.7,6,0,0),cex=1)
for(i in 1:3){
 z=x[study==ids[i]];y=8:1
 plot(0,type="n",xlim=list(c(-.55,1.38),c(-.15,3.6),c(-2.25,.12))[[i]],ylim=c(.4,8.6),axes=F,xlab="",ylab="")
 rect(-5,3.52,5,4.48,col="#EDF3F6",border=NA)
 at=list(c(-.5,0,.5,1),0:3,-2:0)[[i]]
 abline(v=at,col=grid);abline(v=0,lty=2)
 axis(1,at,cex.axis=.85)
 if(i==1)axis(2,y,c("IVW","Wide","DL","Pooled","Grouped","Equal IVW","RMS","Blend"),tick=FALSE,cex.axis=.91)
 mtext(paste(LETTERS[i],ids[i]),3,line=1.25,font=2,adj=0)
 mtext(sprintf("%s   /   %d genes",c("UC","Paediatric UC","PTC")[i],z$n[1]),3,line=.05,adj=0,cex=.86)
 cl=ifelse(z$boxMin*z$boxMax<=0,red,blue)
 segments(z$boxMin,y,z$boxMax,y,lwd=4,col=cl)
 points(z$D1,y,pch=21,bg=ink,col="white",cex=1.13)
 points(z$DU,y-.18,pch=5,col=ink,cex=.87)
}
mtext("Interval score difference  (RMA minus deposited development)",1,outer=T,line=.35)
mtext("Bars: attainable ranges      Filled circles: TMM      Open diamonds: upper quartile",1,outer=T,line=2,cex=.87)
dev.off()
start(6,135)
par(mfrow=c(2,1),mar=c(3.5,7,2.5,1),cex=1)
for(i in 1:2){
 z=s[measurement=="rna"];a=s[measurement=="common"]
 y=3:1
 plot(0,type="n",xlim=c(-2.25,2.65),ylim=c(.5,3.5),axes=F,xlab="",ylab="")
 abline(v=-2:2,col=grid);abline(v=0,lty=2)
 axis(1,-2:2);axis(2,y,ids,tick=F,cex.axis=.88)
 mtext(c("A    Same genes and forecasts across targets","B    Components of the RNA-seq score difference")[i],3,line=.8,adj=0,font=2)
 if(i==1){
 segments(a$delta,y,z$delta,y,col="#A2B6BD",lwd=2)
 points(a$delta,y,pch=22,bg="white",cex=1.3);points(z$delta,y,pch=19,col=blue,cex=1.3)
 }else{
 segments(0,y+.13,z$center,y+.13,lwd=7,col=blue,lend=1)
 segments(0,y-.13,z$halfwidth,y-.13,lwd=7,col=red,lend=1)
 }
 mtext(c("Score difference on RMA arrays (square) and TMM RNA-seq (circle)","Contribution from the centre (teal, upper) and half-width (orange, lower)")[i],1,line=2,cex=.92)
}
dev.off()
