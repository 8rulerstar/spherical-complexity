from iv import IV,phi,Phi,log,sqrt
import numpy as np
for p in [5,7]:
 n=4096
 c=IV(.5+np.arange(n)/(2*n),.5+np.arange(1,n+1)/(2*n))
 A=c+p*(1-c)/2;R=c/A
 def data(t):
  m=phi(t)/Phi(t);u=t+m;j=u-(1-R)*(p-2)*m
  D=sqrt(R)*j-1-R*m*u
  e=(j+(1-c)*(p-2)*m)/(2*sqrt(A))
  sig=log(2*Phi(t))+m.sqr()/2-R*j.sqr()/4-(1-R)*(j+(p-2)*m).sqr()/(2*p)
  return e,D,sig
 assert data(IV(.46875))[0].hi.max()<.5 and data(IV(2.5))[1].lo.min()>0
 for index in [0,1]:
  ends=[]
  for side in [0,1]:
   a=np.full(n,.46875);b=np.full(n,2.5)
   for _ in range(16):
    mid=(a+b)/2;d=data(IV(mid))[index]-(.5 if index==0 else 0)
    assert np.isfinite(d.lo).all() and np.isfinite(d.hi).all()
    left=d.hi<0 if not side else d.lo<=0
    a=np.where(left,mid,a);b=np.where(left,b,mid)
   ends.append(a if not side else b)
  assert (ends[0]<=ends[1]).all()
  t=IV(*ends);e,D,sig=data(t)
  print(p,index,t.lo.min(),t.hi.max(),sig.lo.min(),D.hi.max(),e.lo.min())
  assert sig.lo.min()>.085 and (D.hi.max()<0 if index==0 else e.lo.min()>.5)
a=IV(1)/64
assert (-a*log(a)-(1-a)*log(1-a)).hi<.081
print('PASS')
