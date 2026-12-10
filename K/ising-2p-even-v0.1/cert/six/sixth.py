from backend import *
def expand(rows,kind,n):
 a,b,c,d,l,h=rows.T
 T=IV(a,b); x=IV(c,d); R=x*x; Q=IV(l,h)
 m=iv.phi(T)/iv.Phi(T);u=T+m;r=m*u;v=1-r
 skip=(u.hi<1)|((x*u).hi<.707)
 if kind=='crit':
  z=1+R*r;skip|=((x*u-z).hi<0)
 elif kind=='axis':
  z=x*u;skip|=((x*u-1-R*r).lo>0)
 else:z=IV(0)
 H0=x; H=H0-R*m
 k=m*(u*u-v)
 b20=k*H*H/2+R*(r*r-m*(m*v-u*r))*H+R*R*(T*m*m-T*T*m*r+2*m*m*m*r)/2
 F2=-.5*x
 q=Jet.var(0,Q if n==6 else IV(0),1,n); t=Jet.const(T,1,n)
 P=q.sqr().sqr()
 C=0;res=0
 for s in [1,-1]:
  A=q*s;w=(1+A)/2;corr=A*(R+(1-R)*P)
  y=t+A*H+q*q*F2
  p=Jet.Phi2(y,y,corr); b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/p
  C=C+w*(s-q)*b
  res+=w*(p.log()-(1+A).log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)
 # Bound large p cost separately after Taylor expansion.
 V=res+(1-R)*(1+q*q)*C*C+.5*(q*z+2*x*C).sqr()/(1+q*q)+(1-R)*P/6*(q*(u+4*R*m)+6*C).sqr()/(1+P*q*q)
 return V.c[n],C.c[0].abs().hi
def bound(rows,kind):
 w4,_=expand(rows,kind,4)
 w6,c=expand(rows,kind,6)
 return None,(w4+IV(np.maximum(w6.hi,0))/64).hi,np.zeros(len(rows)),c
