"""Outward upper on this comparator's variational prediction over the whole q interval."""
from certify import A,P,Phi,density,bounds_shape,mv
import csv
def bound(e,p,ng=160,nh=320):
 a,t,_=bounds_shape(e,p);sa=a.sqrt();norm=Phi(t)
 # exact cell masses for H. f(h) is positive on [0,infinity).
 loc=[A(i)*4/nh for i in range(nh+1)]
 cdf=[Phi(x*sa-t) for x in loc]
 mass=[(cdf[i+1]-cdf[i])/norm for i in range(nh)]
 mass.append((1-cdf[-1])/norm)
 out=[]
 for j in range(ng):
  l=A(j)/ng;r=A(j+1)/ng;u=min(max(.5,j/ng),(j+1)/ng)
  where=(A(1)/2 if l<=A(1)/2<=r else (r if r<A(1)/2 else l))
  c=(where*(1-where)).sqrt();res=A(0)
  for x,w in zip(loc,mass):
   k=-l*x/c
   res+=w*(c*density(k)-l*x*Phi(k))
  ub=e-e*(1-r)**2+2*res
  out.append((j,ub))
 return max(out,key=lambda row:float(row[1].upper()))
if __name__=='__main__':
 for p in ('ordinary','spectral'):
  j,up=bound(A('.75'),p)
  print(p,'all q upper',up,'worst panel',j,flush=True)
  assert up<A('.756') and not up<A('.752')
