# Contrast B minus A. y0 and y1 are two versions of the same target.
bounds=function(eA,hA,eB,hB,y0,y1,tol=1e-10){
 n=length(y0)
 stopifnot(n>0,all(lengths(list(eA,hA,eB,hB,y1))==n),all(is.finite(c(eA,hA,eB,hB,y0,y1))),min(hA,hB)>0)
 S=function(e,h,y)2*h+40*pmax(abs(e-y)-h,0)
 d=function(y)S(eB,hB,y)-S(eA,hA,y)
 low=pmin(y0,y1);high=pmax(y0,y1)
 ends=list(eA-hA,eA+hA,eB-hB,eB+hB)
 extrema=function(r){
  l=low-r;u=high+r
  z=c(list(d(l),d(u)),lapply(ends,function(v)d(pmin(u,pmax(l,v)))))
  list(lo=do.call(pmin,z),hi=do.call(pmax,z))
 }
 b=extrema(0);base=d(y1);at1=mean(base);at0=mean(d(y0))
 upper=mean(b$hi);lower=mean(b$lo)
 sg=if(abs(at1)<=tol)0 else sign(at1)
 margin=function(r){
  x=extrema(r)
  if(sg<0)-mean(x$hi) else mean(x$lo)
 }
 if(sg==0 || min(abs(upper),abs(lower))<=tol || (lower<0 && upper>0))radius=0 else {
  a=0;z=max(abs(c(unlist(ends)-low,unlist(ends)-high)))+1
  if(margin(z)>tol)radius=Inf else{
   for(i in 1:44){mid=(a+z)/2;if(margin(mid)>tol)a=mid else z=mid}
   radius=z
  }
 }
 gains=if(sg>0)base-b$lo else b$hi-base
 cost=abs(sum(base))
 m=if(sg==0)0 else if(sum(gains)<cost-tol*n)Inf else which(cumsum(sort(gains,decreasing=TRUE))>=cost-tol*n)[1]
 # Common-lambda interpolation. A hinge has slope jump 40*abs(y1-y0).
 dy=y1-y0;jump=40*abs(dy)/n
 t=(unlist(ends)-y0)/dy
 v=c(-jump,-jump,jump,jump)
 ok=is.finite(t)&t>0&t<1
 o=order(t[ok]);tt=t[ok][o];j=v[ok][o]
 slope=at1-at0-sum(j*(1-tt))
 path=c(at0,at0+cumsum(diff(c(0,tt,1))*(slope+c(0,cumsum(j)))))
 centre=mean(d((y1+y0)/2));lipschitz=40*mean(abs(dy))
 stopifnot(abs(tail(path,1)-at1)<1e-7,lower<=min(path)+1e-7,upper>=max(path)-1e-7,
           lower>=centre-lipschitz-1e-7,upper<=centre+lipschitz+1e-7)
 data.frame(n=n,D0=at0,D1=at1,pathMin=min(path),pathMax=max(path),boxMin=lower,boxMax=upper,
     lipMin=centre-lipschitz,lipMax=centre+lipschitz,radius=radius,minGenes=m,
     meanGainCount=if(sg==0)0 else if(is.infinite(m))Inf else cost/mean(gains))
}
