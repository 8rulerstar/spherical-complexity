from iv import IV,phi,Phi,log
import numpy as np
def check(s,Q):
 t=IV(s);m=phi(t)/Phi(t);r=(t+m)*m
 x=np.linspace(Q,31/32,16385);q=IV(x[:-1],x[1:])
 a=q.sqr()/(1+q.sqr());b=q**8/(1+q**8)
 I=((1+q)*log(1+q)+(1-q)*log(1-q))/2
 V=-I+.5*(1+r).sqr()*(a-b)+1.21875*b-2*log(Phi(t))
 print(s,Q,V.hi.max(),x[V.hi.argmax()])
 return V.hi.max()
if __name__=='__main__':
 for t in [2.5,2.625,2.75,2.875,3,3.0625,3.125,3.25]:
  for q in [.3125,.375,.4375]:check(t,q)
