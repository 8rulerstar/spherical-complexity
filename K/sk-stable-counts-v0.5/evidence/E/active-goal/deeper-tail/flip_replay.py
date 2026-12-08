"""Independent enclosures for every conditional-neighbor tile using rounded interval primitives."""
import csv
import sys
from pathlib import Path
from fractions import Fraction
import math
import numpy as np
from flint import arb as A,ctx
ctx.prec=100
case=sys.argv[1] if len(sys.argv)>1 else '.757'
assert case in ('.757','.7555','.7557','.7558')
direct=case=='.757'
angle_shift=A(0) if direct else 2*(A(case)-A('.755'))
here=Path(__file__).parent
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
m=A('1.514' if direct else '1.51');e=m/2;sig=A('.7')
cal=A('.24065212115793').union(A('.24065212115800')) if direct else A('.26290415929040').union(A('.26290415929046'))
g,k3,k4=map(A,('-.124987897809','.08322','-.01485') if direct else ('-.131386205766','.076','-.0142'))
def energy(x):
    t=(x-m)/sig
    return -(x-e)**2/2+(((k4*t+k3)*t+g)*t+cal)*t
def grid():
    ticks=sorted(set(range(55,905))|set(range(905,4105,7))|set(range(4105,8500,21))|{8500})
    nodes=[A(c)/1000 for c in ticks]
    if direct:nodes=[A('.0527')]+nodes
    # Trapezoidal integration plus the interval second derivative, on an independent mesh.
    masses=[]
    for x,y in zip(nodes,nodes[1:]):
        u=x.union(y);t=(u-m)/sig
        p1=-(u-e)+(((4*k4*t+3*k3)*t+2*g)*t+cal)/sig
        p2=-1+((12*k4*t+6*k3)*t+2*g)/sig**2
        rem=abs(energy(u).exp()*(p2+p1*p1)).upper()*(y-x)**3/12
        masses.append((energy(x).exp()+energy(y).exp())*(y-x)/2+A(0,rem))
    Z=sum(masses,A(0)); assert Z>0
    weights=(np.array([max(0.,tolo(t/Z)) for t in masses]),np.array([tohi(t/Z) for t in masses]))
    return (np.array([tolo(x) for x in nodes[:-1]]),np.array([tohi(x) for x in nodes[1:]])),weights
xb,w=grid();mm=I(1.514 if direct else 1.51);aa=I(-.13848 if direct else -.139)
vv=I(.5508899999997,.5508900000001) if direct else I(.5369999999997,.537)
margin=I(.0527 if direct else .055)
def iexp(z):
    assert np.max(np.maximum(abs(z[0]),abs(z[1])))<51
    y=mul(z,I(1/256));out=I(1/math.factorial(10))
    for i in range(9,-1,-1):out=add(mul(out,y),I(1/math.factorial(i)))
    out=add(out,I(-2e-15,2e-15))
    for _ in range(8):out=binmul(out,out)
    return out
alphas=(0,.25,.5,1,2,4,-1,-3)
coeff=add(I(1),div(mul(aa,sub(xb,mm)),vv))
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
    q=I(1-2*fu,1-2*fl)
    # Guard the preceding two operations independently as well.
    q=sub(I(1),mul(I(2),I(fl,fu)))
    sd=(D(2*np.sqrt(D(fl*D(1-fl)))),U(2*np.sqrt(U(fu*U(1-fu)))))
    # Each row mean is multi-affine in f,r,T, at fixed x. Extremize at vertices.
    def cert(s):
        low=[];high=[]
        for f in (fl,fu):
            fd=mul(I(2),I(f));q=sub(I(1),fd)
            for r in (rl,ru):
                mid=add(mul(q,xb),mul(mul(fd,I(r)),coeff))
                mu=add(mul(I(s),mid),mul(sub(I(1),mul(I(s),q)),I(tl,tu)))
                A0=sub(mu,margin)
                low.append(A0[0]);high.append(A0[1])
        return (np.minimum.reduce(low),np.maximum.reduce(high))
    rawplus,rawminus=cert(1),cert(-1)
    fail=cdf(neg(div(rawplus,sd)))
    flo,fhi=pos_sum(binmul(w,fail))
    estimates=[]
    qvar=mul(sd,sd)
    for lam in (0.,1.5):
        minus=cdf(div(add(rawminus,mul(I(lam),qvar)),sd))
        if lam:
            debit=add(mul(I(lam),sub(add(rawminus,margin),xb)),mul(I(lam*lam/2),qvar))
            minus=binmul(minus,iexp(debit))
        for alpha,mt0 in zip(alphas,mt):
            Zlo,Zhi=pos_sum(binmul(mt0,minus))
            aa=A(alpha)
            # Use logarithms of separate endpoints to allow very large relative ranges.
            prefix=aa*A(float(rl)).union(A(float(ru)))
            zl=(A(float(Zlo)).log()+prefix).lower() if Zlo>0 else A.neg_inf()
            zu=(A(float(Zhi)).log()+prefix).upper()
            assert zu.is_finite()
            estimates.append((zl,zu))
    low=min(z[0] for z in estimates);hi=min(z[1] for z in estimates)
    fmin,fmax,tmin,tmax=map(lambda x:A(float(x)),(fl,fu,tl,tu))
    upper=hb(fu)-(1-fmax)*A(float(flo))+(fmin if hi<0 else fmax)*hi-tmin*tmin/2
    lower=hb(fl)-(1-fmin)*A(float(fhi))+(fmax if low<0 else fmin)*low-tmax*tmax/2
    return (lower-angle_shift*tmax).lower(),(upper-angle_shift*tmin).upper()

def check():
    src=here/f'flip-{case}.csv'
    cells={};tips=0
    for row in np.loadtxt(src,delimiter=','):
        key=tuple(row[:6]);assert key not in cells
        _,val=at(key);assert val<A({'.757':'.0011','.7555':'.000724','.7557':'.000418','.7558':'.000271'}[case]),(key,val)
        cells[key]=float(val.upper())
    def walk(tile):
        if tile in cells:return 1
        fl,fu,rl,ru,tl,tu=tile
        widths=[(fu-fl)*9/max(.012,math.sqrt(fu)),(ru-rl)*max(.009,3*fu),tu-tl]
        k=2*widths.index(max(widths))
        cut=(tile[k]+tile[k+1])/2
        assert tile[k]<cut<tile[k+1]
        left=list(tile);right=list(tile)
        left[k+1]=cut;right[k]=cut
        return walk(tuple(left))+walk(tuple(right))
    domain=(D(float(Fraction(1,100000))),U(float(Fraction(1,100))),-7.,1.462,0.,.35)
    assert walk(domain)==len(cells)
    if case in ('.757','.7555'):assert len(cells)==(7605 if direct else 10247)
    print(case,'independent full-domain upper',max(cells.values()),'verified tiling',len(cells),'cells')
    r,T=(1.2927,.1176) if direct else (1.2887,.11803)
    low,high=at((.01,.01,r,r,T,T))
    mutation='.00060' if direct else ('.00030' if case=='.7555' else '.0002')
    assert low>A(mutation)
    print('same enhanced test at shifted threshold',mutation,'fails:',low,high)
if __name__=='__main__':check()
