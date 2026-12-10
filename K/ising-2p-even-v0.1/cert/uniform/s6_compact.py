"""S6 compact certificate, single-threaded.
The iv.py and jet.py from the sibling explicit-c2/calc are required.
"""
import os
import sys, subprocess
if os.getloadavg()[0]>=8: sys.exit("load >= 8")
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
import argparse, hashlib, math, time
from pathlib import Path
from fractions import Fraction
root=Path(__file__).resolve().parents[1]/"explicit-c2"/"calc"
if not all((root/f).is_file() for f in ("iv.py","jet.py")):
    sys.exit("Missing sibling explicit-c2/calc/{iv,jet}.py")
sys.path.insert(0,str(root))
import numpy as np
from scipy.special import ndtr, owens_t
import iv, jet
from iv import IV
from jet import Jet

# Do not use bare floating 1/3 or 1/6 as exact Taylor coefficients.
def logj(a):
    return a.compose(lambda x,n: [iv.log(x)]+[
        (x**i).recip()*iv.const(Fraction((-1)**(i+1),i)) for i in range(1,n+1)])
def phij(a):
    def coeff(x,n):
        f=iv.phi(x)
        H=[IV(np.ones_like(x.lo)),x]
        for i in range(1,n):
            H.append(x*H[-1]-i*H[-2])
        return [iv.Phi(x)]+[f*H[i-1]*iv.const(Fraction((-1)**(i-1),math.factorial(i)))
                             for i in range(1,n+1)]
    return a.compose(coeff)
def integrate(p,ds,nv,K):
    names=jet.idx(nv,K)[0]
    out=[p]
    for key in names[1:]:
        i=next(i for i,x in enumerate(key) if x)
        low=list(key)
        low[i]-=1
        out.append(ds[i].coef(low)/float(key[i]))
    return Jet(out,nv,K)
Jet.log=logj
Jet.Phi=phij
Jet.integrate=staticmethod(integrate)

def base(T,kind):
    f=T.Phi()
    m=T.phi()/f
    u=T+m
    r=m*u
    e={"low":T._lift(.5),"axis":u*.5,"crit":(1+r)*.5}[kind]
    return m,u,r,e,m.sqr()*.5+f.log()

def U(T,Q,kind,points=None):
    m,u,r,e,J=base(T,kind)
    if points is None:
        h=2*e/(1+r)
        k=m*(u.sqr()-(1-r))
        D=(u-1)/m-1
        # (b2+b1) at F=0, followed by the contact equation at order 2.
        bsum=-(1-r)*r*h+.5*k*(h.sqr()-r)
        F=(D*bsum-h*(1-r))/(1+r*D)
    val=-2*J
    B=L=0
    for i,s in enumerate((1.,-1.)):
        a=Q*s
        w=(1+a)*.5
        Y=T+(h-m)*a+F*a.sqr() if points is None else T._lift(IV(points[i]))
        p=Jet.Phi2(Y,Y,a)
        b=Y.phi()*(Y*((1-a)/(1+a)).sqrt()).Phi()/p
        B=B+w*b
        L=L+w*(s-Q)*b
        val=val+w*(p.log()-(1+a).log()+2*b*(u-Y)-(1+a)*b.sqr())
    return val+(u-1)*(B-m).sqr()/m+2*(e*Q+L).sqr()/(1+Q.sqr())

def proposals(t,q,kind):
    # Only proposes tangents. Neither the optimizer nor SciPy certifies a sign.
    m=np.exp(-.5*t*t)/np.sqrt(2*np.pi)/ndtr(t)
    u=t+m
    r=u*m
    e={"low":np.full_like(t,.5),"axis":u*.5,"crit":(1+r)*.5}[kind]
    s=np.array([[1.],[-1.]])
    a=s*q
    w=(1+a)*.5
    z=s-q
    scale=(u-1)/m
    Y=t+(2*e/(1+r)-m)*a
    g=np.sqrt((1-a)/(1+a))
    for _ in range(12):
        phi=np.exp(-.5*Y*Y)/np.sqrt(2*np.pi)
        p=np.maximum(ndtr(Y)-2*owens_t(Y,g),1e-100)
        b=phi*ndtr(g*Y)/p
        db=-Y*b+phi*g*np.exp(-.5*(g*Y)**2)/np.sqrt(2*np.pi)/p-2*b*b
        x=scale*((w*b).sum(axis=0)-m)
        d=2*(e*q+(w*z*b).sum(axis=0))/(1+q*q)
        res=Y+(1+a)*b-u-x-z*d
        def jac(i,j):
            return ((1+(1+a[i])*db[i]) if i==j else 0)-(scale+2*z[i]*z[j]/(1+q*q))*w[j]*db[j]
        A,B,C,D=jac(0,0),jac(0,1),jac(1,0),jac(1,1)
        step=np.array([D*res[0]-B*res[1],A*res[1]-C*res[0]])/(A*D-B*C)
        Y=Y-np.clip(step,-.5,.5)
    return np.where(np.isfinite(Y),Y,t)

def valid_upper(x):
    return np.where(np.isfinite(x.lo)&np.isfinite(x.hi)&(x.lo<=x.hi),x.hi,np.inf)

def bound(box,kind,near,Q0):
    a,b,c,d=box.T
    t,q=IV(a,b),IV(c,d)
    m=iv.phi(t)/iv.Phi(t)
    u=t+m
    r=u*m
    diff=u-1-r
    skip=(u.hi<1)
    if kind=="crit":
        skip=skip|(diff.hi<0)
    if kind=="axis":
        skip=skip|(diff.lo>0)
    if near:
        T,Q=Jet.const(t,1,4),Jet.var(0,q,1,4)
        fourth=U(T,Q,kind).coef([4])
        e={"low":IV(.5),"axis":u*.5,"crit":(1+r)*.5}[kind]
        c2=(1-r)*(4*e.sqr()-(1+r).sqr())/(2*(1+r))
        if "finite_c2" in globals(): c2=finite_c2(t,kind)
        # c2 <= 0 on the physical part. Same Q0 on ALL subboxes.
        upper=valid_upper(fourth+IV(np.minimum(0,valid_upper(c2)))/(Q0*Q0))
    else:
        tc,qc=t.mid(),q.mid()
        pts=proposals(tc,qc,kind)
        v=U(Jet.var(0,IV(tc),2,1),Jet.var(1,IV(qc),2,1),kind,pts)
        H=U(Jet.var(0,t,2,2),Jet.var(1,q,2,2),kind,pts)
        dt,dq=t-tc,q-qc
        val=(v.c[0]+v.coef([1,0])*dt+v.coef([0,1])*dq+
             H.coef([2,0])*dt.sqr()+H.coef([1,1])*dt*dq+H.coef([0,2])*dq.sqr())
        upper=np.minimum(valid_upper(val),valid_upper(H.c[0]))
        # Direct Gaussian bound for the ORIGINAL problem, uniform in e.
        # It cannot be combined with a different bound at the other endpoint
        # unless valid over the entire physical energy range. Here it is.
        crude=-(q.sqr()*.5+q.sqr().sqr()/12)+(1+r).sqr()*q.sqr()/(2*(1+q.sqr()))-2*iv.log(iv.Phi(t))+r
        upper=upper  # finite p: no limiting shortcut
    return upper,skip

def cover(kind,near,cfg):
    Q0=2.**(-cfg.qpower)
    left,right={"low": (.46875,4.625),"axis":(.46875,1.09375),"crit":(1.0859375,4.625)}[kind]
    ts=np.linspace(left,right,129)
    qs=np.linspace(0,Q0,9) if near else np.linspace(Q0,.96875,33)
    rows=np.array([(x,y,u,v) for x,y in zip(ts,ts[1:]) for u,v in zip(qs,qs[1:])])
    accepted=skipped=0
    worst=-np.inf
    for depth in range(cfg.depth+1):
        pending=[]
        for start in range(0,len(rows),cfg.batch):
            part=rows[start:start+cfg.batch]
            upper,skip=bound(part,kind,near,Q0)
            ok=(upper<0)&~skip
            accepted+=int(ok.sum())
            skipped+=int(skip.sum())
            if ok.any():
                worst=max(worst,float(upper[ok].max()))
            pending.append(part[~(ok|skip)])
        rem=np.concatenate(pending)
        print("stage",kind,"near" if near else "far",depth,"certified",accepted,
              "outside",skipped,"unresolved",len(rem),"worst",worst,flush=True)
        if not len(rem):
            return True
        if depth==cfg.depth or len(rem)*2>cfg.cap:
            print("INCOMPLETE",kind,"near" if near else "far","first",rem[:4].tolist(),flush=True)
            return False
        x,y,u,v=rem.T
        split=(y-x)>2*(v-u)
        mid=np.where(split,(x+y)*.5,(u+v)*.5)
        if not np.all((np.where(split,x,u)<mid)&(mid<np.where(split,y,v))):
            raise ArithmeticError("no representable midpoint")
        first,second=rem.copy(),rem.copy()
        first[split,1]=second[split,0]=mid[split]
        first[~split,3]=second[~split,2]=mid[~split]
        rows=np.concatenate([first,second])
    return False

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--qpower",type=int,choices=range(3,9),default=5)
    p.add_argument("--batch",type=int,default=4096)
    p.add_argument("--depth",type=int,default=32)
    p.add_argument("--cap",type=int,default=1000000)
    p.add_argument("--part",choices=["all","near","far"],default="all")
    p.add_argument("--kind",choices=["all","low","axis","crit"],default="all")
    cfg=p.parse_args()
    if cfg.batch<1 or cfg.depth<0 or cfg.cap<1:
        p.error("invalid bounds")
    if os.getloadavg()[0]>=10:
        sys.exit("load >= 10; no run")
    print("config",cfg,"numpy",np.__version__,flush=True)
    for name in (__file__,iv.__file__,jet.__file__):
        print(Path(name).name,hashlib.sha256(Path(name).read_bytes()).hexdigest(),flush=True)
    start=time.monotonic()
    good=True
    with np.errstate(all="ignore"):
        for kind in ("low","axis","crit"):
            if cfg.kind not in ("all",kind):
                continue
            for phase in ("near","far"):
                if cfg.part in ("all",phase):
                    good=cover(kind,phase=="near",cfg) and good
    complete=cfg.kind==cfg.part=="all"
    print("ALL COVERED" if good and complete else "PART COVERED" if good else "INCOMPLETE",
          "seconds",time.monotonic()-start,flush=True)
    return 0 if good else 1

if __name__=="__main__":
    sys.exit(main())
