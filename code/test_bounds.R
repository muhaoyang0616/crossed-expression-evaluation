source("bounds.R")
set.seed(714)
for(i in 1:100){
 n=sample(2:5,1);a=rnorm(n);b=rnorm(n);u=runif(n,.01,2);v=runif(n,.01,2)
 x=rnorm(n);y=rnorm(n);if(i%%3==0)x[1]=y[1]
 r=bounds(a,u,b,v,x,y)
 loss=function(y,e,h)2*h+40*(pmax(y-e-h,0)+pmax(e-h-y,0))
 f=function(z)loss(z,b,v)-loss(z,a,u)
 t=unique(c(0,1,(c(a-u,a+u,b-v,b+v)-x)/(y-x)))
 p=sapply(t[is.finite(t)&t>=0&t<=1],function(k)mean(f(x+k*(y-x))))
 stopifnot(max(abs(range(p)-c(r$pathMin,r$pathMax)))<1e-8)
 nodes=lapply(1:n,function(j){
  k=c(a[j]-u[j],a[j]+u[j],b[j]-v[j],b[j]+v[j])
  unique(c(x[j],y[j],k[k>=min(x[j],y[j])&k<=max(x[j],y[j])]))
 })
 z=as.matrix(do.call(expand.grid,nodes));w=apply(z,1,function(m)mean(f(m)))
 stopifnot(max(abs(range(w)-c(r$boxMin,r$boxMax)))<1e-8)
 changed=rowSums(sweep(z,2,y,"!="));flip=w*sign(r$D1)<=1e-10
 stopifnot(r$minGenes==if(any(flip))min(changed[flip]) else Inf)
 if(is.finite(r$radius)&&r$radius>1e-6){
  eps=r$radius
  for(j in c(-1,1)){
   w0=eps+j*1e-6
   z0=bounds(a,u,b,v,pmin(x,y)-w0,pmax(x,y)+w0)
   if(j<0)stopifnot(z0$radius>0) else stopifnot(z0$radius==0)
  }
 }
}
z=bounds(c(1,1),c(1,1),c(1,1),c(1,1),c(0,0),c(0,0))
stopifnot(z$minGenes==0,z$radius==0)
print("PASS: 100 exhaustive small problems, common path, subset budgets and ties")
