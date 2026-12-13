library(data.table)
dir.create("figures",showWarnings=FALSE)
blue="#205580";teal="#00796D";rust="#B64727";ink="#1B3042";gray="#526878";line="#D7E1E6"
start=function(i,h){
 cairo_pdf(paste0("figures/Figure",i,".pdf"),width=180/25.4,height=h/25.4,pointsize=9,family="Arial")
 par(col=ink,fg=ink,col.axis=gray,col.lab=ink,las=1,mgp=c(1.8,.45,0),tcl=-.22,bty="n",xaxs="i",yaxs="i")
}
headp=function(s) mtext(s,3,.8,adj=0,font=2,cex=.97,col=ink)
names0=c("UC","PTC")
g=fread("gene_examples.tsv")
start(1,171);par(mfrow=c(2,2),mar=c(3.25,3.6,2.4,1),oma=c(1.6,0,0,0),cex=1)
for(t in names0)for(k in c("O","R")){
 d=g[task==t&dev==k];n=if(t=="UC")11 else 5
 plot(0,type="n",xlim=c(-n,n),ylim=c(-n,n),xlab="Predicted contrast",ylab="Observed contrast",axes=FALSE)
 at=if(n==11)seq(-10,10,5) else seq(-4,4,2)
 abline(h=at,v=at,col="#E7ECEF");axis(1,at);axis(2,at)
 abline(0,1,lty=2,col=gray);abline(0,sum(d$e*d$y)/sum(d$e^2),col=ink,lwd=1.6)
 for(b in c(TRUE,FALSE)){v=d[inside==b];points(v$e,v$y,pch=16,cex=.49,col=adjustcolor(if(b)teal else rust,.6))}
 headp(paste(c("A","B","C","D")[(match(t,names0)-1)*2+match(k,c("O","R"))],"  ",t,"  /  ",if(k=="O")"O development, R target" else "R development, R target"))
 text(-.94*n,.86*n,sprintf("Coverage  %.1f%%",100*mean(d$inside)),adj=0,cex=.9)
}
par(fig=c(0,1,0,.052),mar=rep(0,4),oma=rep(0,4),new=T)
plot.new();legend("center",legend=c("Inside interval","Outside interval","Identity","Projection"),pch=c(16,16,NA,NA),lty=c(NA,NA,2,1),col=c(teal,rust,gray,ink),horiz=T,bty="n",cex=.95)
dev.off()
r=fread("results.tsv");s=fread("joint_summary.tsv")
start(2,135);par(mfrow=c(2,2),mar=c(3.5,5.7,2.4,1.5),cex=1)
for(t in names0){
 d=r[task==t & method=="grouped"]
 lev=c("O","R","N","C");labs=c("Deposited","RMA","No QN","Centred")
 plot(0,type="n",xlim=c(0,4),ylim=c(0,4),axes=FALSE,xlab="Target processing",ylab="")
 for(i in 1:4)for(j in 1:4){
 v=d[dev==lev[i]&target==lev[j],score];a=(v-min(d$score))/diff(range(d$score))
 rect(j-1,4-i,j,5-i,col=colorRampPalette(c("#DFEFEB","#F6F3E9","#E39673"))(101)[1+round(100*a)],border="white",lwd=2)
 text(j-.5,4.5-i,sprintf("%.3f",v),cex=.89)
 }
 axis(2,3.5:0.5,labs,tick=F,cex.axis=.88);axis(1,0.5:3.5,c("O","R","N","C"),tick=F)
 headp(paste(if(t=="UC")"A" else "B","  ",t,"  /  Interval score"))
}
for(t in names0){
 d=s[task==t&variable=="score"][match(c("diagonal","common","development","assessment"),contrast)]
 lim=if(t=="UC")c(-2,.3) else c(-.5,.3)
 plot(0,type="n",xlim=lim,ylim=c(.55,4.5),axes=FALSE,ylab="",xlab="Change in interval score")
 axis(1);axis(2,4:1,c("Both","Fixed R","Dev. avg.","Target avg."),tick=F,cex.axis=.87)
 abline(v=0,col=gray,lty=2);abline(h=1:4,col=line)
 segments(d$lo,4:1,d$hi,4:1,col=blue,lwd=2);points(d$estimate,4:1,pch=21,bg=teal,col="white",cex=1.25)
 headp(paste(if(t=="UC")"C" else "D","  ",t,"  /  Paired contrasts"))
}
dev.off()
a=fread("anchors.tsv")[method=="grouped"]
start(3,157);par(mfrow=c(1,2),mar=c(3.6,9.4,2.5,.8),oma=c(2.4,0,0,0),cex=1)
for(t in names0){
 d=a[task==t][order(test,dev1)]
 v=range(c(0,d$fixed,d$diagonal,d$other));w=diff(v)
 plot(0,type="n",xlim=v+c(-.08,.08)*w,ylim=c(.45,12.55),axes=FALSE,ylab="",xlab="Change in score")
 abline(h=1:12,col=line);abline(v=0,lty=2,col=gray)
 id=function(x)sub("GSE","",x)
 axis(2,12:1,paste0(id(d$dev1),"+",id(d$dev2)," / ",id(d$test)),tick=F,cex.axis=.84)
 axis(1,cex.axis=.85)
 for(i in 1:12){y=13-i;v=c(d$diagonal[i],d$fixed[i],d$other[i]);segments(min(v),y,max(v),y,col=gray)
 points(v,y+c(.16,0,-.16),pch=c(15,16,17),col=c(gray,teal,rust),cex=.92)}
 headp(paste(if(t=="UC")"A" else "B","  ",t,"  /  12 designs"))
}
par(fig=c(0,1,0,.066),mar=rep(0,4),oma=rep(0,4),new=T)
plot.new();legend("center",horiz=T,legend=c("Both changed","Target R","Target O"),pch=c(15,16,17),col=c(gray,teal,rust),bty="n",cex=.9)
dev.off()
start(4,138);par(mfrow=c(2,2),mar=c(3.4,5.6,2.3,1.1),cex=1)
for(t in names0){
 d=r[task==t&dev=="R"&target=="R"][order(score)]
 plot(0,type="n",xlim=c(0,if(t=="UC")4.2 else 2.6),ylim=c(.45,8.6),axes=FALSE,xlab="Interval score",ylab="")
 axis(1);axis(2,8:1,d$method,tick=F,cex.axis=.84)
 rect(0,8:1-.32,d$width,8:1+.32,col=blue,border=NA)
 rect(d$width,8:1-.32,d$score,8:1+.32,col="#DD8961",border=NA)
 headp(paste(if(t=="UC")"A" else "B","  ",t,"  /  Width and miss penalty"))
}
z=fread("rotation_summary.tsv")[method=="grouped"]
for(t in names0){
 plot(0,type="n",xlim=c(.75,5.25),ylim=c(0,12.6),axes=FALSE,xlab="Genes selected",ylab="Designs with lower score")
 axis(1,1:5,c(100,500,1000,2000,5000),cex.axis=.84);axis(2,seq(0,12,3));abline(h=seq(0,12,3),col=line)
 for(k in c("O","R")){
 d=z[task==t&selection==k][order(size)]
 lines(1:5,d$better,col=if(k=="O")rust else teal,lty=if(k=="O")1 else 2,lwd=1.5)
 points(1:5,d$better,col=if(k=="O")rust else teal,pch=if(k=="O")1 else 16,cex=if(k=="O")1.45 else .78)
 }
 legend("bottomright",legend=c("O ranking","R ranking"),pch=c(1,16),col=c(rust,teal),bty="n",cex=.85)
 headp(paste(if(t=="UC")"C" else "D","  ",t,"  /  Fixed R target"))
}
dev.off()
