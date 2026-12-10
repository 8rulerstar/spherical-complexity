from backend import *
def trial(t,x,q,z,p):
 m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t);u=t+m;R=x*x
 s=np.array([[1.],[-1.]])
 a=q*s;w=(1+a)/2;P0=q**(p-2);r=a*(R+(1-R)*P0);g=np.sqrt((1-r)/(1+r))
 y=t+a*(x*z/(1+R*u*m)-R*m)
 K=(1-R)*(1-P0)/(1-q*q)+2*R/(1+q*q)+(1-R)*p*P0/(1+q**p)
 sp=z/x+(p-2)*m
 for _ in range(10):
  P=np.maximum(ndtr(y)-2*owens_t(y,g),1e-100)
  ph=np.exp(-y*y/2)/np.sqrt(2*np.pi)
  b=ph*ndtr(g*y)/P
  db=-y*b+ph*g*np.exp(-.5*(g*y)**2)/np.sqrt(2*np.pi)/P-2*b*b
  C=((s-q)*w*b).sum(axis=0)
  L=K*C+x*q*z/(1+q*q)+(1-R)*P0*q*sp/(1+q**p)
  f=y+(1+r)*b-u-(s-q)*L
  def J(i,j):return (1+(1+r[i])*db[i] if i==j else 0)-(s[i]-q)*K*(s[j]-q)*w[j]*db[j]
  A,B,E,D=J(0,0),J(0,1),J(1,0),J(1,1)
  y-=np.clip(np.array([D*f[0]-B*f[1],A*f[1]-E*f[0]])/(A*D-B*E),-.5,.5)
 P=ndtr(y)-2*owens_t(y,g)
 b=np.exp(-y*y/2)/np.sqrt(2*np.pi)*ndtr(g*y)/P
 C=((s-q)*w*b).sum(axis=0)
 val=(w*(np.log(P)-2*np.log(ndtr(t))-np.log1p(a)+2*b*(t-y)-(b-m)**2-r*b*b)).sum(axis=0)
 return val+(1-R)*(1-P0)*C*C/(1-q*q)+.5*(q*z+2*x*C)**2/(1+q*q)+(1-R)*P0/p*(q*sp+p*C)**2/(1+q**p)
def run(p):
 delta=np.sin(np.linspace(.005,np.pi/2,49))**2*p/(p+2)
 x=np.sqrt(1-delta);W=x*x+2*delta/p
 def data(t):
  m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t);u=t+m;j=u-delta*(p-2)*m
  return (W*j+2*delta*(1-2/p)*m)/(2*np.sqrt(W))-.5,x*j-1-x*x*u*m,x*j
 def root(i):
  lo=np.zeros_like(x);hi=lo+24
  for _ in range(55):
   mid=(lo+hi)/2;left=data(mid)[i]<0
   lo=np.where(left,mid,lo);hi=np.where(left,hi,mid)
  return (lo+hi)/2
 t0=root(0);t1=root(1)
 t=t0+np.array([0,.25,.5,.75,.95,.99,1])[:,None]*(t1-t0)
 z=data(t)[2];t,X,Z,q=np.broadcast_arrays(t[:,:,None],x[None,:,None],z[:,:,None],np.linspace(.03125,.96875,61))
 t,X,Z,q=[v.ravel() for v in (t,X,Z,q)]
 v=trial(t,X,q,Z,p)/q**4
 if not np.all(np.isfinite(v)):raise ArithmeticError
 i=v.argmax();print(p,len(v),int((v>=0).sum()),v[i],t[i],X[i],q[i],flush=True)
for p in range(8,256,2):run(p)
