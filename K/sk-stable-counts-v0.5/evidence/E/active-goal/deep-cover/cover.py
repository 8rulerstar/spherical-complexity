"""Verify a conditional partner-count bound by boxes in flip fraction, mean and shift."""
from pathlib import Path
from fractions import Fraction as Fr
from math import sqrt
import sys
import numpy as np
from flint import arb as A,ctx
ctx.prec=80
D=np.load(Path(__file__).with_name('histogram.npz'))
hx,hy,ml,mh,cp,cm=[D[k] for k in ('hx','hy','ml','mh','cp','cm')]
# Positive exact bin-integrals times a one-sided upper for the exponential multiplier.
alphas=(0.,.25,.5,1.,2.,4.,-1.,-3.)
P=[]
for alpha in alphas:
    bound=hy if alpha>=0 else hx
    P.append(np.array([float((A(float(h))*A(alpha)+A('1e-12')).exp().upper()) for h in bound]))
P=np.asarray(P)*mh*(1+1e-12)
b=.055;m=1.51;v=.537;a=-.139
def uphi(z):
    j=np.minimum(np.maximum(np.ceil(1000*(z+2e-8)),-10500),10500).astype(int)+10500
    return np.where(z>10.499999,1.,cp[j])
def lphi(z):
    j=np.minimum(np.maximum(np.floor(1000*(z-2e-8)),-10500),10500).astype(int)+10500
    return np.where(z< -10.499999,0.,cm[j])
def quotient(mu,lo,hi):
    return np.where(mu>=0,mu/lo,mu/hi)
def weight(q):
    if q==0:return 0.
    q=A(float(q))
    return float((-q*q.log()-(1-q)*(1-q).log()).upper())+4e-14
def bound(flo,fhi,rlo,rhi,tlo,thi):
    sdmin=2*sqrt(flo*(1-flo)); sdmax=2*sqrt(fhi*(1-fhi))
    def top(x,sgn):
        coef=1+a*(x-m)/v
        r=np.where(sgn*coef>=0,rhi,rlo)
        def cell(f):return sgn*((1-2*f)*x+2*f*r*coef)+(1-sgn*(1-2*f))*thi-b
        return quotient(np.maximum(cell(flo),cell(fhi)),sdmin,sdmax)
    posmax,negmax=top(hy,1),top(hx,-1)
    failure=max(0.,float(ml@lphi(-posmax))-3e-12)
    # min of linear-tilted disagreement-site mass bounds.
    z=P@uphi(negmax)
    factors=[]
    for i,alpha in enumerate(alphas):
        base=A(float(z[i]+max(1.,z[i])*5e-12)).log() + A(alpha)*(A(float(rhi if alpha>=0 else rlo))-A('1.51'))
        factors.append(float(base.upper())+3e-12)
    lm=min(factors)
    out=weight(fhi)-(1-fhi)*failure+(flo if lm<0 else fhi)*lm-tlo*tlo/2
    return out+3e-11
def run(fmin,fmax,limit):
    # Endpoints rounded to exact binary fractions outward on the outermost physical box.
    fmin=np.nextafter(float(fmin),-np.inf);fmax=np.nextafter(float(fmax),np.inf)
    todo=[((fmin,fmax),(-7.,1.456),(0.,.35))]
    boxes=[];work=0
    while todo:
        tile=todo.pop();work+=1
        flo,fhi=tile[0];rlo,rhi=tile[1];tlo,thi=tile[2]
        R=bound(flo,fhi,rlo,rhi,tlo,thi)
        if R<limit:
            boxes.append((flo,fhi,rlo,rhi,tlo,thi,R))
            continue
        if work%200000==0:print('progress',work,len(boxes),tile,R,flush=True)
        widths=[(fhi-flo)*9/max(.012,sqrt(fhi)),(rhi-rlo)*max(.009,3*fhi),thi-tlo]
        j=int(np.argmax(widths));lo,hi=tile[j]
        if hi-lo<5e-11:
            print('stalled',tile,R,flush=True);return None
        mid=(hi+lo)/2
        for pair in ((lo,mid),(mid,hi)):
            child=list(tile);child[j]=pair;todo.append(tuple(child))
    assert 2*len(boxes)-1==work
    return boxes
if __name__=='__main__':
    start,stop=map(Fr,sys.argv[1:3])
    assert Fr('.00015')<=start<stop<=Fr('.01')
    mutation=bound(.01,.01,1.253,1.253,.11955,.11955)
    assert .001 < mutation < .001465
    print('same conditional bound at .001 threshold FAIL',mutation)
    result=run(start,stop,.001465)
    if result is None:sys.exit(1)
    if (start,stop)==(Fr('.00015'),Fr('.01')):assert len(result)==5199
    np.savetxt(f'boxes-{start.numerator}-{start.denominator}-{stop.numerator}-{stop.denominator}.csv',
               result,delimiter=',',fmt='%.17g',header='f_lo,f_hi,r_lo,r_hi,t_lo,t_hi,conditional_partner_upper')
    print('f interval',start,stop,'leaves',len(result),'largest conditional upper',max(row[-1] for row in result),flush=True)
