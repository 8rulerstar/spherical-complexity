"""Second evaluator. Plackett's integral and rotated independent Gaussian coordinates."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from multiprocessing import Pool
import os
import contact
from cover import EL,EH,LEFT,RIGHT,START,ball,entropy,A,S,ctx,P
from flint import acb
from verify import normal,cdf
ctx.prec=143

@lru_cache(40000)
def single(ex):
    m=ball(2*ex)
    lo,hi=A('.8'),A('2.2')
    def f(t):
        r=normal(t)/cdf(t)
        return (1-r*(t+r))*m*m-(2-m)*(t+r)**2
    assert f(lo)>0>f(hi)
    for _ in range(84):
        mid=(lo+hi)/2
        if f(mid)>0:lo=mid
        elif f(mid)<0:hi=mid
        else:break
    t=lo.union(hi)
    a=(t+normal(t)/cdf(t))/m
    # Direct normalizer, evaluated with the single-state canonical multipliers.
    k=t*a-m/2;g=(1-a*a)/2
    return A(2).log()-m*m/4-a.log()+t*t/2+cdf(t).log()-k*m-g*(m*m+2-m)

def point(t,r):
    angle=r.asin()
    def f(theta,analytic):
        return (-t*t/(1+theta.sin())).exp()
    return cdf(t)**2+acb.integral(f,0,angle,rel_tol=1e-23,abs_tol=1e-23).real/(2*A.pi())
def orth(t,r,degree):
    v=point(t[0].lower(),r[0].lower()).union(point(t[0].upper(),r[0].upper()))
    assert v>0
    out=S([v],prec=degree)
    if degree>1:
        dy=2*normal(t)*cdf(t*((1-r)/(1+r)).sqrt())
        ds=(-t*t/(1+r)).exp()/(2*A.pi()*(1-r*r).sqrt())
        out+=(dy*t.derivative()+ds*r.derivative()).integral()
    return out
def rotated(z,r,l,g,n):
    u,v=1+r,1-r
    A1,A2=1-2*g*u,1-2*g*v
    I=u/(2*A1);C=v/(2*A2);mu=(z+u*l)/A1
    s=(I+C).sqrt();c=(I-C)/(I+C);t=mu/s
    p=orth(t,c,n)
    J=-(A1*A2).log()/2+(2*g*z*z+2*l*z+u*l*l)/A1+p.log()
    return J,mu,s,I,C,t,c,p
def row(z,r,l,g,n):
    J,mu,s,I,C,t,c,p=rotated(z,r,l,g,n)
    mean=mu+I/s*2*normal(t)*cdf(t*(C/I).sqrt())/p
    return (1+r)*J/2-z*z/2+(mean-2*z)**2/2

def upper(q,trial,n):
    q=S([q,1] if n==2 else [q],prec=n)
    a,b,k,g=trial
    assert g<0
    return A(2).log()+entropy((1+q)/2)+row(a,q,k,g,n)+row(b,-q,k,g,n)

def rectangle(args):
    el,eh,l,r,x=args
    q=(l+r)/2;s=(r-l)/2
    mid=upper(ball(q),x,1)[0]
    der=upper(ball(l).union(ball(r)),x,2)[1]
    ep=[]
    for e in (el,eh):
        m=ball(2*e)
        ep.append(-2*x[2]*m-2*x[3]*(m*m+2-m)-2*single(e))
    return (mid+max(v.upper() for v in ep)+abs(der)*ball(s)).upper()
def recheck(line):
    el,eh,l,r=map(F,line[:4]);x=list(map(A,line[4:8]))
    pending=[(l,r)];accepted=[]
    while pending:
        a,b=pending.pop()
        try:
            ans=rectangle((el,eh,a,b,x))
            if ans<0:
                accepted.append(float(ans));continue
        except (ValueError,ArithmeticError,ZeroDivisionError):pass
        if b-a<(r-l)/1024:raise ValueError(('uncertified stored trial',line))
        mid=(a+b)/2
        pending.extend(((a,mid),(mid,b)))
    return len(accepted),max(accepted)

def covers(rows):
    events=defaultdict(list)
    for k,(a,b,l,r,*_) in enumerate(rows):
        assert START<=a<b<=EH and F('.1')<=l<r<=F('.998')
        events[a].append((k,1));events[b].append((k,-1))
    active=set();ends=sorted(events)
    assert ends[0]==START and ends[-1]==EH
    for a,b in zip(ends,ends[1:]):
        for k,sign in events[a]:
            if sign>0:active.add(k)
            else:active.remove(k)
        intervals=sorted((rows[k][2],rows[k][3]) for k in active)
        p=F('.1')
        for l,r in intervals:
            if a>=EL and p==LEFT:p=RIGHT
            assert p==l
            p=r
        assert p==F('.998')
    return len(ends)-1

def block(z,r,l,g,k):
    J,mu,s,I,C,t,c,p=rotated(z,r,l,g,k)
    pt=2*normal(t)*cdf(t*(C/I).sqrt())/p
    pc=(-t*t/(1+c)).exp()/(2*A.pi()*(1-c*c).sqrt()*p)
    m=mu+I*pt/s
    # g-derivatives of I,C and mu.
    I1,C1,mu1=4*I*I,4*C*C,4*I*mu
    t1=mu1/s-t*(I1+C1)/(2*(I+C))
    c1=((1-c)*I1-(1+c)*C1)/(I+C)
    s2=mu*mu+s*s+(pt*t1+pc*c1)/2
    return J,m,s2

def main():
    data=list(csv.reader((P/'middle-boxes.csv').open()))[1:]
    rows=[tuple(map(F,line[:4])) for line in data]
    assert len(rows)==6993
    ns=covers(rows)
    with Pool(int(os.environ.get('MAP_THREADS','4'))) as pool:validated=list(pool.imap(recheck,data,chunksize=5))
    print('middle',len(rows),'verified subintervals',sum(v[0] for v in validated),'widest upper',max(v[1] for v in validated),'partition e strips',ns,flush=True)
    # The two analytic tail controls: binomial Hamming bound and concavity of J.
    for ee in [START,EH]:
        margin=single(ee)/2-entropy(A('.001'))
        assert margin>0
        print('Hamming margin J/2-H(.001)',ee,margin,flush=True)
    with (P/'contact-boxes.csv').open() as fp:
        contactrows=[tuple(map(F,line[:4])) for line in list(csv.reader(fp))[1:]]
    base=[v for v in contactrows if v[3]>v[2]]
    ray=[v for v in contactrows if v[3]==v[2]]
    assert base[0][:3]==(EL,EH,LEFT) and base[-1][3]==RIGHT
    assert all(a[:2]==b[:2]==(EL,EH) and a[3]==b[2] for a,b in zip(base,base[1:]))
    assert ray[0][0]==EH and ray[-1][1]==F('.75')
    assert all(a[1]==b[0] and a[2:]==b[2:] for a,b in zip(ray,ray[1:]))
    contact.block=block
    with Pool(int(os.environ.get('MAP_THREADS','4'))) as pool:
        deriv=list(pool.imap(local,contactrows,chunksize=3))
    print('contact',len(base),len(ray),'sup dq2',max(q for e,q in deriv[:len(base)]),'inf de',min(e for e,q in deriv),flush=True)
    q0=F('.747551290266')
    for ee,lower in [(F('.74564467728126'),False),(F('.74564467728129'),True)]:
        _,_,slope,x=contact.enclose(ee,ee,q0,q0,tiny=True)
        excess=contact.rates(x,ball(q0),ball(ee))[0][0]-2*single(ee)
        assert (excess>0 if lower else excess+slope*slope/A('.18')<0)
        print('contact sign',ee,excess,flush=True)
    e1,e2=F('.74564467728126'),F('.74564467728129')
    for q,side in [(F('.747551290263'),1),(F('.747551290269'),-1)]:
        signs=[]
        for i in range(59):
            lo=e1+(e2-e1)*i/59
            hi=e1+(e2-e1)*(i+1)/59
            _,_,slope,_=contact.enclose(lo,hi,q,q,tiny=True)
            signs.append((side*slope).lower())
        assert min(signs)>0
        print('contact q endpoint',q,'inward derivative lower',min(signs),flush=True)
    # Same rectangle computation at an energy with a known strictly positive true excess.
    bad=EH
    x=[A(v) for v in contact.proposal(bad,q0)]
    b=rectangle((bad,bad,q0,q0,x))
    _,_,slope,x=contact.enclose(bad,bad,q0,q0,tiny=True)
    positive=contact.rates(x,ball(q0),ball(bad))[0][0]-2*single(bad)
    assert positive>0 and b>0 and not b<positive
    print('control extend middle to .74564469 at .747551290266: FAIL, true excess',positive,'upper',b,flush=True)
    _,c,_,_=contact.enclose(F('.74564467728'),F('.74564467728'),q0,q0,tiny=True)
    assert c>A('-.14')
    print('control false q curvature -.14: FAIL, true curvature',c,flush=True)

def local(row):
    v,w=contact.enclose(*row,full=(row[2]<row[3]))[:2]
    return float(v.lower()),float(w.upper())
if __name__=='__main__':main()
