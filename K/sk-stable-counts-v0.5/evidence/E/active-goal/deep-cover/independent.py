"""Independent enclosures for every conditional-neighbor tile using rounded interval primitives."""
import csv
from pathlib import Path
from fractions import Fraction
import math
import numpy as np
from flint import arb as A,ctx
ctx.prec=100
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
m=A('1.51');e=m/2;sig=A('.7')
cal=A('.26290415929040').union(A('.26290415929046'))
def energy(x):
    t=(x-m)/sig
    return -(x-e)**2/2+(((A('-.0142')*t+A('.076'))*t+A('-.131386205766'))*t+cal)*t
def grid():
    ticks=sorted(set(range(55,905))|set(range(905,4105,7))|set(range(4105,8500,21))|{8500})
    nodes=[A(c)/1000 for c in ticks]
    # Trapezoidal integration plus the interval second derivative, on an independent mesh.
    masses=[]
    for x,y in zip(nodes,nodes[1:]):
        u=x.union(y);t=(u-m)/sig
        p1=-(u-e)+(((4*A('-.0142')*t+3*A('.076'))*t+2*A('-.131386205766'))*t+cal)/sig
        p2=-1+((12*A('-.0142')*t+6*A('.076'))*t+2*A('-.131386205766'))/sig**2
        rem=abs(energy(u).exp()*(p2+p1*p1)).upper()*(y-x)**3/12
        masses.append((energy(x).exp()+energy(y).exp())*(y-x)/2+A(0,rem))
    Z=sum(masses,A(0)); assert Z>0
    weights=(np.array([max(0.,tolo(t/Z)) for t in masses]),np.array([tohi(t/Z) for t in masses]))
    return (np.array([tolo(x) for x in nodes[:-1]]),np.array([tohi(x) for x in nodes[1:]])),weights
xb,w=grid();mm=I(1.51);aa=I(-.139);vv=I(.5369999999997,.537)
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
                A0=sub(mu,I(.055))
                low.append(A0[0]);high.append(A0[1])
        return div((np.minimum.reduce(low),np.maximum.reduce(high)),sd)
    fail=cdf(neg(cert(1))); minus=cdf(cert(-1))
    flo,fhi=pos_sum(binmul(w,fail))
    estimates=[]
    for alpha,mt0 in zip(alphas,mt):
        Zlo,Zhi=pos_sum(binmul(mt0,minus))
        if Zlo<=0:
            # Lower endpoint is only needed for the mutation at a singleton.
            Zlo=1e-300
        aa=A(alpha)
        z=A(float(Zlo)).union(A(float(Zhi))).log()+aa*A(float(rl)).union(A(float(ru)))
        estimates.append(z)
    low=min(z.lower() for z in estimates);hi=min(z.upper() for z in estimates)
    fmin,fmax,tmin,tmax=map(lambda x:A(float(x)),(fl,fu,tl,tu))
    upper=hb(fu)-(1-fmax)*A(float(flo))+(fmin if hi<0 else fmax)*hi-tmin*tmin/2
    lower=hb(fl)-(1-fmin)*A(float(fhi))+(fmax if low<0 else fmin)*low-tmax*tmax/2
    return lower.lower(),upper.upper()

def check():
    src=here/'boxes-3-20000-1-100.csv'
    cells={};tips=0
    for row in np.loadtxt(src,delimiter=','):
        key=tuple(row[:6]);assert key not in cells
        _,val=at(key);assert val<A('.001475'),(key,val)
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
    domain=(D(float(Fraction(3,20000))),U(float(Fraction(1,100))),-7.,1.456,0.,.35)
    assert walk(domain)==len(cells)==5199
    print('independent interval histogram bins',len(w[0]),'normal grid',len(phis),'verified disjoint leaves',len(cells),'largest local upper',max(cells.values()))
    mutation,mutation_hi=at((.01,.01,1.253,1.253,.11955,.11955))
    # Shrinking target for the same positive certificate at a fixed interior row test.
    print('altered partner threshold .001 evaluated at witness',mutation,mutation_hi)
    assert mutation>A('.001')
if __name__=='__main__':check()
