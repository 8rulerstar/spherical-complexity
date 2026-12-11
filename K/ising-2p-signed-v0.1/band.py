from backend import *
def test(T,x,Q,h):
 R=x*x; m=iv.phi(T)/iv.Phi(T);u=T+m;r=m*u
 H=h*x-R*m
 t=Jet.const(T,1,4);q=Jet.var(0,Q,1,4);P=q*q*q*q*q*q*IV(-.46875,.46875)
 res=0;C=0
 for s in [1,-1]:
  a=q*s; w=(1+a)/2; corr=a*(R+(1-R)*P)
  y=t+a*H
  p=Jet.Phi2(y,y,corr); b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/p
  C+=w*(s-q)*b
  res+=w*(p.log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)
 V=res+(1-R)*(1-P)*C*C/(1-q*q)+2*x*C*(q*h*(1+R*r)+x*C)/(1+q*q)
 return V.c[4].hi,C.c[0].abs().hi
from gauss import check
def run(lo,hi,Q,N=8):
 ts=np.linspace(lo,hi,round((hi-lo)*32)+1);xs=np.linspace(.25,1,17);qs=np.linspace(0,Q,round(Q*64)+1);hs=np.linspace(0,1,N+1)
 a=np.array([[t,t1,x,x1,q,q1,h,h1] for t,t1 in zip(ts,ts[1:]) for x,x1 in zip(xs,xs[1:]) for q,q1 in zip(qs,qs[1:]) for h,h1 in zip(hs,hs[1:])])
 v,c=np.concatenate([np.array(test(*[IV(s[:,i],s[:,i+1]) for i in (0,2,4,6)])).T for s in np.array_split(a,math.ceil(len(a)/4096))]).T
 v=v.reshape(-1,len(qs)-1,N).max(axis=0);c=c.reshape(-1,len(qs)-1,N).max(axis=(0,1))
 w=IV(1-qs[:-1]/Q)
 w=(1-IV(qs[:-1])/Q)**4-(1-IV(qs[1:])/Q)**4
 avg=(IV(np.maximum.accumulate(v,axis=0))*w[:,None])
 ub=sum(avg[i] for i in range(len(qs)-1))+(iv.sqrt(IV(1.21875))*IV(Q).sqr()+iv.sqrt(IV(8))*IV(Q)*IV(c)).sqr()
 z=IV(hs[1:])
 margin=IV(1)/12+z.sqr()/(2*(1+IV(Q).sqr()))+(1-z.sqr())*.484375/IV(Q).sqr()
 print('layer',lo,hi,Q,len(a),'max diff',(ub-margin).hi,'vmax',v.max(),'cmax',c.max(),flush=True)
 return check(lo,Q)<0 and np.all((ub-margin).hi<0)
if __name__=='__main__':
 print(run(*map(float,sys.argv[1:4]),int(sys.argv[4])))
