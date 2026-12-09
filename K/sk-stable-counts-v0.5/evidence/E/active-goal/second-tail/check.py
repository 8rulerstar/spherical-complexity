"""Conditional count for compact polynomial row, Rayleigh and squared-bond gates."""
import math,sys,json,csv
from fractions import Fraction
from pathlib import Path
import numpy as np
from flint import arb as A,ctx
ctx.prec=90
here=Path(__file__).parent
cfg=json.loads(Path(sys.argv[1]).read_text())
def av(x):return A(x[0]).union(A(x[1])) if isinstance(x,list) else A(x)
def hi(x):return np.nextafter(float(x.upper()),np.inf)
def lo(x):return np.nextafter(float(x.lower()),-np.inf)
def mid(x):return float(x.mid())
m,e,b,L,wid=map(lambda s:av(cfg[s]),('mean','depth','margin','upper','scale'))
assert abs(m-2*e)<A('1e-20')
v,a,tau=map(lambda s:av(cfg[s]),('variance','rayleigh','bond'))
assert 0<tau and tau<=1 and v>0
coef=[A(0)]+[av(j) for j in cfg['coefficients']]
def poly(z,c):
    out=A(0)
    for j in reversed(c):out=out*z+j
    return out
def dcoef(c):return [i*c[i] for i in range(1,len(c))]
def pot(x):
    z=(x-m)/wid
    return -(x-e)*(x-e)/2+poly(z,coef)
# Small bins at the row cutoff, with two coarser grids beyond it.
knots=sorted(set([Fraction(cfg['margin']),Fraction(cfg['upper'])]+
    [Fraction(i,1000) for i in (*range(1,1000),*range(1000,4400,5),*range(4400,10000,15))
     if Fraction(cfg['margin'])<Fraction(i,1000)<Fraction(cfg['upper'])]))
nodes=[A(x.numerator)/x.denominator for x in knots]
cx,cy=np.array([lo(z) for z in nodes[:-1]]),np.array([hi(z) for z in nodes[1:]])
masses=[]
for x,y in zip(nodes,nodes[1:]):
    u=x.union(y);z=(u-m)/wid
    dp=-(u-e)+poly(z,dcoef(coef))/wid
    dd=-1+poly(z,dcoef(dcoef(coef)))/(wid*wid)
    rem=abs((dp*dp+dd)*pot(u).exp()).upper()*(y-x)**3/24
    masses.append((y-x)*pot((x+y)/2).exp()+A(0,rem))
norm=sum(masses,A(0));assert norm>0
wl=np.array([max(0.,lo(p/norm)) for p in masses]);wh=np.array([hi(p/norm) for p in masses])
assert wl.sum()<1<wh.sum() and wh.sum()-wl.sum()<.0002
divisor=3000
idx=12*divisor
normals=[(-A(i)/(divisor*A(2).sqrt())).erfc()/2 for i in range(-idx,idx+1)]
cl=np.array([lo(x) for x in normals]);ch=np.array([hi(x) for x in normals])
def n_upper(z):
    i=np.clip(np.ceil((z+1e-7)*divisor),-idx,idx).astype(int)
    return np.where(z>11.999,1.,ch[i+idx])
def n_lower(z):
    i=np.clip(np.floor((z-1e-7)*divisor),-idx,idx).astype(int)
    return np.where(z< -11.999,0.,cl[i+idx])
def eupper(x):
    assert np.max(abs(x))<51.
    y=x/256;p=0.*y+1/math.factorial(10)
    for k in range(9,-1,-1):p=p*y+1/math.factorial(k)
    p+=8e-15
    for k in range(8):p=np.nextafter(p*p,np.inf)
    return p
la=np.array([0.,.25,.5,1.,2.,4.,-1.,-3.])
pivot=mid(m);va=mid(v);aa=mid(a);bb=mid(b);t=mid(tau)
assert hi(v)-lo(v)<2e-10 and .1<va<1. and 1<pivot<2 and abs(aa)<.5 and .4<t<=1.
U=np.stack([wh*eupper(x*((cy if x>=0 else cx)-pivot)+1e-11)*(1+1e-13) for x in la])
def hbin(f):
    f=A(float(f));return hi(-f*f.log()-(1-f)*(1-f).log())+3e-13
def rectangle(cell):
    fl,fu,rl,ru,tl,tu=cell
    Rmax=2*fu*max(abs(rl),abs(ru))
    Rmin=2*fl*max(rl,0.,-ru)
    al2hi=Rmax*Rmax/va+1e-11;al2lo=max(0.,Rmin*Rmin/va-1e-11)
    Qhi=4*fu*(1-fu)+1e-14;Qlo=4*fl*(1-fl)-1e-14
    if al2lo>Qhi:return (-1.,False)
    Vlo=max(t*Qlo,Qlo-(1-t)*al2hi)-2e-11
    Vhi=Qhi-(1-t)*al2lo+2e-11
    assert Vlo>0
    sl,su=math.sqrt(Vlo),math.sqrt(Vhi)
    def normupper(z):return np.where(z>=0,z/sl,z/su)
    def meanmax(x,sg):
        # The numerator is multi-affine in f,r,T, so coordinatewise endpoints suffice.
        out=np.full(len(x),-np.inf)
        for T in (tl,tu):
            c=1+(aa-(1-t)*T)*(x-pivot)/va
            r=np.where(sg*c>=0,ru,rl)
            for f in (fl,fu):
                top=sg*((1-2*f)*x+2*f*r*c)+(1-sg*(1-2*f))*T
                out=np.maximum(out,top)
        return out+5e-10
    # On the documented box |2fr(a−(1−t)T)/v|<q, so each bin has monotone mean.
    zpos=meanmax(cy,1);zneg=meanmax(cx,-1)
    fail=max(0.,float(wl@n_lower(-normupper(zpos-bb)))-3e-12)
    neg=[]
    for lam in (0.,1.5):
        prob=n_upper(normupper(zneg-bb+lam*Vhi))
        if lam:prob*=eupper(lam*(zneg-cx)+lam*lam*Vhi/2+1e-11)
        Zs=U@prob
        for i,alpha in enumerate(la):
            z=A(float(Zs[i]+max(1.,Zs[i])*5e-12)).log()+A(float(alpha))*A(float(ru if alpha>=0 else rl))
            neg.append(hi(z)+3e-12)
    nmin=min(neg)
    Tmin=max(tl,-tu,0.)
    return hbin(fu)-(1-fu)*fail+(fl if nmin<0 else fu)*nmin-Tmin*Tmin/2+3e-11,True
def initial():
    fmin=np.nextafter(float(Fraction(cfg['flip_min'])),-np.inf);fmax=np.nextafter(float(Fraction(cfg['flip_max'])),np.inf)
    rmin=lo(m-L)-.000001;rmax=hi(m-b)+.000001;ts=.35
    assert 1-2*fmax-2*fmax*max(abs(rmin),abs(rmax))*(abs(aa)+(1-t)*ts)/va>0
    assert hbin(fmax)<ts*ts/2
    return (fmin,fmax,rmin,rmax,-ts,ts)
def main():
    init=initial();stack=[init];leaves=0;top=-1.;hits=0
    ceiling=float(cfg['partner_upper'])
    while stack:
        cell=stack.pop();val,feasible=rectangle(cell)
        if val<ceiling-1e-12:
            leaves+=1
            if feasible:top=max(top,val)
            else:hits+=1
            continue
        fl,fu,rl,ru,tl,tu=cell
        strength=np.array([(fu-fl)*9/max(.009,math.sqrt(fu)),(ru-rl)*max(.009,3*fu),tu-tl])
        k=2*int(np.argmax(strength))
        if cell[k+1]-cell[k]<2e-9:raise ValueError(('undecided',cell,val))
        cut=(cell[k]+cell[k+1])/2
        for seg in ((cell[k],cut),(cut,cell[k+1])):
            p=list(cell);p[k:k+2]=seg;stack.append(tuple(p))
    J=av(cfg['one_body_lower'])-(tau-1-tau.log())/2
    print('depth',e,'squared-bond ratio',tau,'leaf count',leaves,'infeasible leaves',hits)
    print('maximum verified conditional upper',top,'one-state conditional rate lower',J)
    if 'primary_leaves' in cfg:assert leaves==cfg['primary_leaves']
    assert top<ceiling and av(cfg['partner_upper'])<J
    assert hbin(init[0])<float(J.lower())
    return leaves,top
if __name__=='__main__':main()
