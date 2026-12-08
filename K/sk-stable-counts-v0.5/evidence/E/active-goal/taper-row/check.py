"""Independent row Legendre transform and noncommuting 2 x 2 Gram checks."""
from math import sqrt,pi
import numpy as np
from scipy.special import roots_legendre,ndtr,logsumexp
from scipy.optimize import root
def row(t,b,a):
 sigma=1/sqrt(a);h=np.exp(-t*t/2)/sqrt(2*pi)/ndtr(t)
 return b+sigma*(t+h),sigma**2*(1-h*(t+h))
def nodes(t,b,a,cut):
 m,v=row(t,b,a)
 x,wt=roots_legendre(64)
 if cut:
  x=(x+1)*6+b
  z=np.log(wt)-(sqrt(a)*(x-b)-t)**2/2
 else:
  x=10*x*sqrt(v)+m;z=np.log(wt)-(x-m)**2/(2*v)
 return x-m,z-logsumexp(z)
params=((1.06,.01,1.04),(1.12,.022,.98))
m1,v1=row(*params[0]);m2,v2=row(*params[1])
def entropy(t,cut,toward):
 q=t*toward[0];W=t*toward[1];w=t*toward[2]
 l1,l2=W-m1*q,W-m2*q
 x,wx=nodes(*params[0],cut);y,wy=nodes(*params[1],cut)
 f,g=np.broadcast_arrays(x[:,None],y[None,:]); f,g=f.flatten(),g.flatten()
 ref=(wx[:,None]+wy).flatten()
 X=np.array([f,g,f*f-v1,g*g-v2]);Y=np.array([f,g,f*g])
 B=l1/v1*f+l2/v2*g+w/(v1*v2)*f*g
 base=np.exp(ref);V=(X*base)@X.T
 k=X@(base*(q*B+B*B/2))
 fourth=.5*k@np.linalg.solve(V,k)-q*(base@B**3)/6-(base@B**4-3*(base@B**2)**2)/24
 target=np.array([0.,0.,0.,0.,l1,l2,w])
 stats=[np.vstack((X,Y)),np.vstack((X,-Y))]
 def evaluate(a,ret=False):
  value=a@target;grad=target.copy()
  for S,p in zip(stats,((1+q)/2,(1-q)/2)):
   z=ref+a@S;lg=logsumexp(z)
   grad-=p*(S@np.exp(z-lg));value-=p*lg
  return value if ret else grad
 r=root(evaluate,[0.,0.,0.,0.,l1/v1,l2/v2,w/(v1*v2)],tol=1e-10)
 assert max(abs(evaluate(r.x)))<1e-9
 return evaluate(r.x,True),fourth
for toward in ((.3,-.58,.9),(-.6,.4,-1.19),(0,.62,.87)):
 ratios=[];expect=None
 for t in (.022,.011,.0055):
  ig,bg=entropy(t,False,toward);it,bt=entropy(t,True,toward)
  expect=(bg-bt)/t**4
  ratios.append((ig-it)/t**4)
 est=(4*ratios[-1]-ratios[-2])/3
 assert abs(est-expect)<4e-5,(est,expect)
 print('row',toward,'quartic',expect,'scaled differences',ratios,'extrapolated',est)
# True field columns need not have identical means. Direct channel Gram.
def raw(q,W,w):
 l1=W-m1*q;l2=W-m2*q;W2=w+(m1+m2)*W-m1*m2*q
 G=np.array([[1,q],[q,1]]);H=np.array([[m1,W],[W,m2]])
 K=np.array([[m1*m1+v1,W2],[W2,m2*m2+v2]])
 S=K-H@np.linalg.solve(G,H)
 a,Q=np.linalg.eigh(G);B=(Q/np.sqrt(a))@Q.T
 M=B@H@B;U=B@S@B
 I=-np.log(np.linalg.det(S)/(v1*v2))/2
 cc=(np.trace(M@M)-m1*m1-m2*m2)/4+(U.trace()-v1-v2-np.log(np.linalg.det(U)/(v1*v2)))/2
 poly=-np.log1p(-q*q)/2-(np.trace(M@M)-m1*m1-m2*m2)/4-(U.trace()-v1-v2)/2
 assert abs(poly-(I-cc))<1e-12
 return poly
for W,w in [(.49,-.1),(-.18,.16)]:
 assert abs(raw(0,W,w)-W**2/2)<1e-12
 print('raw Gram',W,w,'q=0',raw(0,W,w),'q=.17',raw(.17,W,w))

# A pointwise nonpositive row correction would miss the cross branch at q=0.
ig,_=entropy(.022,False,(0,.62,.87));it,_=entropy(.022,True,(0,.62,.87))
assert ig-it>3e-8
print('nonpositive row correction at q=0 rejected;',ig-it)
