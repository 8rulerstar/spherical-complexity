import numpy as np
from scipy.special import ndtr,owens_t
from scipy.optimize import brentq
def data(t,R,p):
 m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t); u=t+m; j=u-(1-R)*(p-2)*m
 return m,u,j,np.sqrt(R)*j-1-R*u*m
def crit(R,p):return brentq(lambda t:data(t,R,p)[3],.5,30)
def calc(t,R,p,q):
 m,u,j,D=data(t,R,p)
 s=np.array([[1.],[-1.]])
 a=q*s; w=(1+a)/2; r=a*(R+(1-R)*q**(p-2)); g=np.sqrt((1-r)/(1+r))
 Y=t+a*(R*j/(1+R*u*m)-R*m)
 K=(1-R)*(1-q**(p-2))/(1-q*q)
 for _ in range(12):
  P=ndtr(Y)-2*owens_t(Y,g)
  b=np.exp(-Y*Y/2)/np.sqrt(2*np.pi)*ndtr(g*Y)/P
  C=((s-q)*w*b).sum(axis=0)
  L=K*C+R*(q*j+2*C)/(1+q*q)+(1-R)*q**(p-2)*(q*(j+(p-2)*m)+p*C)/(1+q**p)
  Y+=.7*(u+(s-q)*L-Y-(1+r)*b)
 val=(w*(np.log(P)-2*np.log(ndtr(t))-np.log1p(a)+2*b*(t-Y)-(b-m)**2-r*b*b)).sum(axis=0)
 val+=K*C*C+R/2*(q*j+2*C)**2/(1+q*q)+(1-R)/p*q**(p-2)*(q*(j+(p-2)*m)+p*C)**2/(1+q**p)
 return Y,val
if __name__=='__main__':
 for p in [4,6,8,10,16,32,128,1000]:
  for c in [.5,.52,.556,.7,.95,.999]:
   R=c/(c+p*(1-c)/2); t=crit(R,p);q=np.linspace(.01,.96875,200)
   y,v=calc(t,R,p,q);print(p,c,round(t,3),round(v[0]/1e-8,4),round(max(v/q**4),5),round(q[(v/q**4).argmax()],3))
