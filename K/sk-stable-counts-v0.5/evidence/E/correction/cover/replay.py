"""Independent Gaussian coordinates, correlation integration, and rectangle tiling checks."""
from pathlib import Path
import sys, csv, math
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from multiprocessing import Pool
import os
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parents[1]/'map'))
import alternate as alt
from alternate import A,S,ctx,normal,cdf,entropy
from slab import BANDS
ctx.prec=147;ctx.cap=14
def rat(x):
    x=F(x);return A(x.numerator)/x.denominator
def enclosure(a,b):return rat(a).union(rat(b))
def rate(t,m,v):
    inv=(t+normal(t)/cdf(t))/m;l=t*inv-m/2;g=(1-inv**2)/2
    direct=(A(2).log()-m*m/4-inv.log()+t*t/2+cdf(t).log()-l*m-g*(m*m+v))
    return l,g,direct
@lru_cache(100000)
def J(e,p):
    m=2*rat(e);v=2-m-rat(p);lo,hi=F(1),F(23,10)
    def test(x):
        t=rat(x);s=normal(t)/cdf(t);u=t+s
        return (1-s*u)/(u*u)-v/(m*m)
    assert test(lo)>0>test(hi)
    for _ in range(100):
        t=(lo+hi)/2;f=test(t)
        if f>0:lo=t
        elif f<0:hi=t
        else:break
    return rate(enclosure(lo,hi),m,v)[-1]
def tile(rows,minimum,maximum):
    events=defaultdict(list)
    for i,(a,b,l,r) in enumerate(rows):
        assert minimum<=a<b<=maximum and F('.10')<=l<r<=F('.998')
        events[a].append((i,1));events[b].append((i,-1))
    es=sorted(events);active=set();assert es[0]==minimum and es[-1]==maximum
    for a,b in zip(es,es[1:]):
        for idx,typ in events[a]:
            if typ==1:active.add(idx)
            else:active.remove(idx)
        ranges=sorted((rows[k][2],rows[k][3]) for k in active)
        assert ranges[0][0]==F('.1') and ranges[-1][1]==F('.998') and all(x[1]==y[0] for x,y in zip(ranges,ranges[1:]))
    return len(es)-1
def check_mid(line):
    p,e0,e1,ql,qr=map(F,line[:5]);tr=tuple(map(A,line[5:9]));xx=tr[2:4]
    def base(e):
        m=2*rat(e);M=m*m+2-m-rat(p);return -2*xx[0]*m-2*xx[1]*M-2*J(e,p)
    bias=max(base(e0).upper(),base(e1).upper());count=0
    def check(l,r):
        nonlocal count
        q=(2*l+3*r)/5;box=enclosure(l,r)
        mid=alt.upper(rat(q),tr,1)[0];der=alt.upper(box,tr,2)[1]
        val=mid+bias+der*(box-rat(q))
        if val.is_finite() and val<0:count+=1;return
        assert r-l>(qr-ql)/256
        m=(l+r)/2;check(l,m);check(m,r)
    check(ql,qr);return count
def mids():
    data=list(csv.reader((P/'middle.csv').open()))[1:]
    with Pool(int(os.getenv('COVER_THREADS',4))) as pool:
        for aa,bb,ss in BANDS:
            a,b,p=map(F,(aa,bb,ss));rr=[r for r in data if F(r[0])==p]
            strips=tile([tuple(map(F,r[1:5])) for r in rr],a,b)
            leaves=sum(pool.imap(check_mid,rr,chunksize=6))
            assert min(J(a,p).lower(),J(b,p).lower())>entropy(rat('.001'))
            print('middle, tail replay',ss,aa,bb,leaves,'e strips',strips,flush=True)
def family(t,p):
    lam=normal(t)/cdf(t);u=t+lam;V=1-u*lam
    m=2*(2-p)*u/(u+(u*u+4*(2-p)*V).sqrt())
    v=2-m-p;l,g,J=rate(t,m,v)
    return m,v,l,g,J
def upp(params,q0,order):
    m,v,l,g,J=params;e=m/2
    q=S([q0,1],prec=order);l=l+(A('.54')-A('.8')*(e-A('.70')))*q*q;g=g+(e-1)*q*q
    val=A(2).log()-2*l*m-2*g*(m*m+v)-2*J
    for r in (q,-q):
        z=e+e*v*r/(2-v)+(e-1)*r*r
        val+=alt.row(z,r,l,g,order)-(1+r)/2*((1+r)/2).log()
    return val
def center(line):
    p,l,r=map(F,line[:3]);pa=rat(p);qh=rat('.1')
    def check(lo,hi):
        try:
            m,v,ll,g,J=family(S([enclosure(lo,hi),1],prec=3),pa);e=m/2
            dd=2*(J[2]*e[1]-J[1]*e[2])/(e[1]**3)
            params=[x[0] for x in (m,v,ll,g,J)]
            m,v,ll,g,J=params
            base=-v*pa*(2-v+m)/(2*(2-v))
            a=upp(params,A(0),12)
            T=a[4]+sum(a[k].upper().max(A(0))*qh**(k-4) for k in (6,8,10))
            good=e[1]>0 and dd<0 and g<0
            for i in range(8):
                rem=upp(params,enclosure(F(i,80),F(i+1,80)),13)[12]
                if not rem.is_finite() or not base+qh*qh*(T+rem.upper().max(A(0))*qh**8).upper().max(A(0))<0:
                    good=False;break
            if good:return 1
        except (ArithmeticError,ValueError,ZeroDivisionError):pass
        assert hi-lo>(r-l)/1024
        mid=(lo+hi)/2;return check(lo,mid)+check(mid,hi)
    return check(l,r)
def centers():
    with Pool(int(os.getenv('COVER_THREADS',4))) as pool:
        data=list(csv.reader((P/'center.csv').open()))[1:]
        for aa,bb,ss in BANDS:
            a,b,p=map(F,(aa,bb,ss));rr=[r for r in data if F(r[0])==p]
            assert all(F(x[2])==F(y[1]) for x,y in zip(rr,rr[1:]))
            assert family(rat(rr[0][1]),rat(p))[0]<2*rat(a) and family(rat(rr[-1][2]),rat(p))[0]>2*rat(b)
            print('center replay',ss,aa,bb,sum(pool.imap(center,rr,chunksize=3)),flush=True)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='middle':mids()
    else:centers()
