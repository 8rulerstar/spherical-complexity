"""[수치만] Upper trial for a fourth-moment gate and its Gaussian remainder."""
from pathlib import Path
import sys
import math
import numpy as np
from scipy.special import ndtr, owens_t
from scipy.optimize import differential_evolution, minimize, brentq
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parent/'pair'))
from pair import one, solve, evaluate
from numpy.polynomial.polynomial import polymul
def truncated(t,sd,d,p):
    # Integrals of (X-d)^j in the positive half-line.
    z=t/sd; P=ndtr(z); edge=sd*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    a=[P]
    for j in range(1,p+1):
        a.append((t-d)*a[-1]+(sd*sd*(j-1)*a[-2] if j>=2 else 0)+(-d)**(j-1)*edge)
    return np.array(a)

def raw(a,r,l,g,d=0,p=8):
    up=1+r;un=1-r;vp=up/(1-2*g*up);vm=un/(1-2*g*un)
    sig=math.sqrt((vp+vm)/2); rr=(vp-vm)/(vp+vm)
    mu=(a/up+l)*vp;t=mu/sig
    cond=truncated(mu*(1-rr),sig*math.sqrt(1-rr*rr),d,p)
    pr=ndtr(t)-2*owens_t(t,math.sqrt((1-rr)/(1+rr)))
    edge=sig*math.exp(-t*t/2)/math.sqrt(2*math.pi)
    ret=[pr]
    for j in range(1,p+1):
        ret.append((mu-d)*ret[-1]+(sig*sig*(j-1)*ret[-2] if j>=2 else 0)+edge*((-d)**(j-1)*cond[0]+rr*cond[j-1]))
    return np.array(ret)/pr

def coeff(e,q,d,h2,ret=False):
    l,g,s,A,t,M=one(e)
    zz=solve(q,e,M,[e,e,l,g]);w=(1+q)/2
    m0=truncated(t/math.sqrt(A),1/math.sqrt(A),d,4)/ndtr(t)
    y0=m0[4]-2*h2*m0[2]+h2*h2
    many=[raw(a,r,*zz[-2:],d=d) for a,r in zip(zz[:2],(q,-q))]
    Y=[];Y2=[];V=[]
    for m in many:
        Y.append(m[4]-2*h2*m[2]+h2*h2)
        Y2.append(m[8]-4*h2*m[6]+6*h2*h2*m[4]-4*h2**3*m[2]+h2**4)
        V.append(m[2]-m[1]**2)
    weighted=np.array([w,1-w]);v=np.array(V);y=np.array(Y);y2=np.array(Y2)
    deriv=2*(y0-weighted@y);quad=2*weighted@y2+4*v@y2
    k=max(0,-deriv/(2*quad))
    if max(2*k*y)>.5:return 0 if not ret else (0,0)
    gain=k*deriv+2*k*k*(weighted@y2)+4*k*k*sum(v*y2/(1-2*k*y)**2)
    return (gain,k) if ret else gain
if __name__=='__main__':
    for e in [.74565,.7457,.746,.747,.75]:
        q=.74755 if e<.7465 else .81
        result=minimize(lambda x:coeff(e,q,*x),[2.1,1.4],bounds=[(1.85,4),(.05,8)],tol=1e-13)
        print(e,q,result.x,coeff(e,q,*result.x,ret=True))
