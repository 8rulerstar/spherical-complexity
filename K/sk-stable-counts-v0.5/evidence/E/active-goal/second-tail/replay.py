"""Independent enclosures for every conditional-neighbor tile using rounded interval primitives."""
import csv
import sys
from pathlib import Path
from fractions import Fraction
import math
import numpy as np
from flint import arb as A,ctx
ctx.prec=100
import json
cfg=json.loads(Path(sys.argv[1]).read_text())
def av(x): return A(x[0]).union(A(x[1])) if isinstance(x,list) else A(x)
def D(x):return np.nextafter(np.asarray(x,dtype=float),-np.inf)
def U(x):return np.nextafter(np.asarray(x,dtype=float),np.inf)
def tohi(x):return U(float(x.upper()))
def tolo(x):return D(float(x.lower()))
def I(lo,hi=None):return (D(lo),U(lo if hi is None else hi))
def add(x,y):return (D(x[0]+y[0]),U(x[1]+y[1]))
def neg(x):return (-x[1],-x[0])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    c=[x[0]*y[0],x[1]*y[1],x[0]*y[1],x[1]*y[0]]
    return (D(np.minimum.reduce(c)),U(np.maximum.reduce(c)))
def div(x,y):
    assert np.all(y[0]>0)
    return mul(x,(D(1/y[1]),U(1/y[0])))
def binmul(x,y):
    return (D(x[0]*y[0]),U(x[1]*y[1]))
def pos_sum(x):
    # Pairwise interval addition by explicit binary tree. Inputs are nonnegative.
    lo=np.asarray(x[0]);hi=np.asarray(x[1])
    pad=2**math.ceil(math.log2(len(lo)))-len(lo)
    if pad:lo=np.pad(lo,(0,pad));hi=np.pad(hi,(0,pad))
    while len(lo)>1:
        lo=D(lo[::2]+lo[1::2]);hi=U(hi[::2]+hi[1::2])
    return lo[0],hi[0]
def cdf_arb(z):return (-z/A(2).sqrt()).erfc()/2
gridcount=2500; offset=12*gridcount
phis=[cdf_arb(A(i)/gridcount) for i in range(-offset,offset+1)]
gl=np.asarray([tolo(t) for t in phis]);gh=np.asarray([tohi(t) for t in phis])
def cdf(x):
    ii=np.floor(D(x[0]*gridcount));jj=np.ceil(U(x[1]*gridcount))
    left=np.where(ii< -offset,0,gl[np.clip(ii,-offset,offset).astype(int)+offset])
    right=np.where(jj>offset,1,gh[np.clip(jj,-offset,offset).astype(int)+offset])
    return (np.maximum(0.,left),np.minimum(1.,right))
m,e,scale,margin,upper,ray,var,tau=map(lambda k:av(cfg[k]),('mean','depth','scale','margin','upper','rayleigh','variance','bond'))
poly=[A(0)]+[av(c) for c in cfg['coefficients']]
def der(c):return [j*c[j] for j in range(1,len(c))]
def ev(z,coeff):
    p=A(0)
    for a in reversed(coeff):p=p*z+a
    return p
def energy(x):return -(x-e)*(x-e)/2+ev((x-m)/scale,poly)
def grid(extra=()):
    ticks=sorted(set([Fraction(cfg['margin']),Fraction(cfg['upper'])]+list(extra)+[
       Fraction(i,1000) for i in list(range(1,905))+list(range(905,4105,7))+list(range(4105,10000,21))
       if Fraction(cfg['margin'])<Fraction(i,1000)<Fraction(cfg['upper'])]))
    nodes=[A(x.numerator)/x.denominator for x in ticks]
    masses=[]
    for x,y in zip(nodes,nodes[1:]):
        u=x.union(y);t=(u-m)/scale
        p1=-(u-e)+ev(t,der(poly))/scale;p2=-1+ev(t,der(der(poly)))/scale**2
        rem=abs(energy(u).exp()*(p2+p1*p1)).upper()*(y-x)**3/12
        masses.append((energy(x).exp()+energy(y).exp())*(y-x)/2+A(0,rem))
    norm=sum(masses,A(0));assert norm>0
    p=(np.array([max(0.,tolo(z/norm)) for z in masses]),np.array([tohi(z/norm) for z in masses]))
    return (np.array([tolo(x) for x in nodes[:-1]]),np.array([tohi(x) for x in nodes[1:]])),p
xb,w=grid()
def fromarb(x):return (tolo(x),tohi(x))
mm,aa,vv,marginI,tauI=map(fromarb,(m,ray,var,margin,tau))
def iexp(z):
    assert np.max(np.maximum(abs(z[0]),abs(z[1])))<51
    y=mul(z,I(1/256));out=I(1/math.factorial(10))
    for i in range(9,-1,-1):out=add(mul(out,y),I(1/math.factorial(i)))
    out=add(out,I(-2e-15,2e-15))
    for _ in range(8):out=binmul(out,out)
    return out
alphas=(0,.25,.5,1,2,4,-1,-3)
centered=div(sub(xb,mm),vv)
mt=[]
for alpha in alphas:
    ab=mul(I(alpha),sub(xb,mm))
    ex=(np.array([tolo(A(float(z)).exp()) for z in ab[0]]),
        np.array([tohi(A(float(z)).exp()) for z in ab[1]]))
    mt.append(binmul(w,ex))
def hb(f):
    ff=A(float(f))
    return -ff*ff.log()-(1-ff)*(1-ff).log()
def at(tile):
    fl,fu,rl,ru,tl,tu=tile
    fi=I(fl,fu);ri=I(rl,ru);ti=I(tl,tu)
    # Feasibility of a partner can only restrict the range of the projection norm.
    qlo=4*A(float(fl))*(1-A(float(fl)));qhi=4*A(float(fu))*(1-A(float(fu)))
    if rl*ru<=0:r2l=A(0)
    else:r2l=A(float(min(abs(rl),abs(ru))))**2
    r2h=A(float(max(abs(rl),abs(ru))))**2
    a2l=(4*A(float(fl))**2*r2l/var).lower();a2h=(4*A(float(fu))**2*r2h/var).upper()
    if a2l>qhi:return A.neg_inf(),A.neg_inf()
    bot=max((tau*qlo).lower(),(qlo-(1-tau)*a2h).lower())
    top=(qhi-(1-tau)*a2l).upper()
    assert bot>0 and top>=bot
    varint=bot.union(top)
    sd=fromarb(varint.sqrt())
    # The aligned numerator is jointly multi-affine, including in the signed latent shift.
    # Center the shift coefficient at each f,r corner and retain a whole interval in T.
    def cert(sign):
        low=[];high=[]
        for f in (fl,fu):
            fd=mul(I(2),I(f));q=sub(I(1),fd)
            for r in (rl,ru):
                fr=mul(fd,I(r))
                base=mul(I(sign),add(mul(q,xb),mul(fr,add(I(1),mul(aa,centered)))))
                tc=sub(sub(I(1),mul(I(sign),q)),mul(mul(mul(I(sign),fr),sub(I(1),tauI)),centered))
                raw=sub(add(base,mul(tc,ti)),marginI);low.append(raw[0]);high.append(raw[1])
        return (np.minimum.reduce(low),np.maximum.reduce(high))
    rawplus,rawminus=cert(1),cert(-1)
    fail=cdf(neg(div(rawplus,sd)))
    flo,fhi=pos_sum(binmul(w,fail))
    estimates=[]
    qvar=fromarb(varint)
    for lam in (0.,1.5):
        minus=cdf(div(add(rawminus,mul(I(lam),qvar)),sd))
        if lam:
            debit=add(mul(I(lam),sub(add(rawminus,marginI),xb)),mul(I(lam*lam/2),qvar))
            minus=binmul(minus,iexp(debit))
        for alpha,mt0 in zip(alphas,mt):
            Zlo,Zhi=pos_sum(binmul(mt0,minus))
            alphaA=A(alpha)
            # Use logarithms of separate endpoints to allow very large relative ranges.
            prefix=alphaA*A(float(rl)).union(A(float(ru)))
            zl=(A(float(Zlo)).log()+prefix).lower() if Zlo>0 else A.neg_inf()
            zu=(A(float(Zhi)).log()+prefix).upper()
            assert zu.is_finite()
            estimates.append((zl,zu))
    low=min(z[0] for z in estimates);hi=min(z[1] for z in estimates)
    fmin,fmax,tmin,tmax=map(lambda x:A(float(x)),(fl,fu,tl,tu))
    least=max(tl,-tu,0.);most=max(abs(tl),abs(tu))
    upper=hb(fu)-(1-fmax)*A(float(flo))+(fmin if hi<0 else fmax)*hi-A(float(least))**2/2
    lower=hb(fl)-(1-fmin)*A(float(fhi))+(fmax if low<0 else fmin)*low-A(float(most))**2/2
    return lower.lower(),upper.upper()
def check():
    J=av(cfg['one_body_lower'])-(tau-1-tau.log())/2
    start=(D(float(Fraction(cfg['flip_min']))),U(float(Fraction(cfg['flip_max']))),tolo(m-upper)-.000001,tohi(m-margin)+.000001,-.35,.35)
    assert hb(start[1])<A('.35')**2/2 and hb(start[0])<J
    threshold=av(cfg['partner_upper'])
    assert threshold<J
    leaves=0;top=-1.;stack=[start]
    while stack:
        cell=stack.pop();lb,ub=at(cell)
        if ub<threshold:
            leaves+=1;top=max(top,float(ub));continue
        fl,fu,rl,ru,tl,tu=cell
        widths=[(fu-fl)*9/max(.009,math.sqrt(fu)),(ru-rl)*max(.009,3*fu),tu-tl]
        k=2*widths.index(max(widths));cut=(cell[k]+cell[k+1])/2
        if cell[k+1]-cell[k]<2e-9:raise ArithmeticError((cell,lb,ub))
        left=list(cell);right=list(cell);left[k+1]=cut;right[k]=cut
        stack.extend((left,right))
    assert top<float(threshold.lower())
    print('outward arithmetic, trapezoidal histogram. Leaves',leaves,'upper',top,'one-state lower',J)
    if 'witness' in cfg:
        f,r,t,cap=cfg['witness'];cell=tuple(x for v in (f,r,t) for x in (v,v))
        lower,upperbound=at(cell)
        print('strengthened cap',cap,'fails on',cell,'enclosure',lower,upperbound)
        assert lower>A(str(cap))
    if 'replay_leaves' in cfg:assert leaves==cfg['replay_leaves']
if __name__=='__main__':check()
