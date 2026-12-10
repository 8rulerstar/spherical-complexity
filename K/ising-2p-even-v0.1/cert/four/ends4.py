from iv import IV,phi,Phi,log,sqrt
import numpy as np
def data(t,R):
 m=phi(t)/Phi(t);u=t+m;j=u-2*(1-R)*m; W=(1+R)/2
 e=(W*j+(1-R)*m)/(2*sqrt(W))
 D=sqrt(R)*j-1-R*u*m
 y=j*R/(2*sqrt(W))
 sig=log(2*Phi(t))+m.sqr()/2-j.sqr()*R/4-(1-R)*(j+2*m).sqr()/8
 return e,D,sig
g=np.linspace(25/64,1,1025)
R=IV(g[:-1],g[1:])
e,D,_=data(IV(.46875),R)
hi=data(IV(1.875),R)[1]
print('at t=.46875 max e,D',e.hi.max(),D.hi.max(),'at 1.875 min D',hi.lo.min())
assert e.hi.max()<.5 and D.hi.max()<0 and hi.lo.min()>0
for i in range(2):
 ends=[]
 for side in [0,1]:
  lo=np.full(1024,.46875);hi=np.full(1024,1.875)
  for k in range(15):
   mid=(lo+hi)/2
   x=data(IV(mid),R)[i]-(.5 if i==0 else 0)
   left=(x.hi<0 if side==0 else x.lo<=0)
   lo=np.where(left,mid,lo);hi=np.where(left,hi,mid)
  ends.append(lo if side==0 else hi)
 lo,hi=ends
 assert np.all(lo<=hi)
 t=IV(lo,hi);e,D,sig=data(t,R)
 print(i,'min sig',sig.lo.min(),'max D',D.hi.max(),'min e',e.lo.min())
 assert sig.lo.min()>.05 and (D.hi.max()<0 if i==0 else e.lo.min()>.5)
x=IV(1/128);assert (-x*log(x)-(1-x)*log(1-x)).hi<.046
print('PASS')
