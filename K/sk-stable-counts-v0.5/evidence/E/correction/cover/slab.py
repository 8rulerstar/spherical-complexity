"""Fixed positive variance slacks, with a continuous joint energy and overlap cover."""
import csv,sys,math
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from multiprocessing import Pool
import os
P=Path(__file__).absolute().parent
E=P.parents[1]
sys.path[:0]=[str(E/'lower/exact'),str(E/'pair')]
import verify as ver
from verify import A,S,ctx
from pair import one,solve,evaluate
import numpy as np
ctx.prec=120
ctx.cap=11
# Each fixed slack is independently certified on the listed depth range.
BANDS=[('.70','.745','.01'),('.70','.7456','.001'),('.70','.74564','.0001'),
       ('.74564','.745644','.00001'),('.745644','.74564467','.00000001')]
def rat(x):
    x=F(x);return A(x.numerator)/x.denominator
def box(x,y):return rat(x).union(rat(y))
def sep(e,slack):
    l,g,j,pr,t,M=one(float(e),float(slack));return t
@lru_cache(60000)
def prm(e,p):
    m=2*rat(e);v=2-m-rat(p)
    t=sep(e,p);c=A(float(t))
    h=A('1.e-13');lo=(c-h).lower();hi=(c+h).upper()
    def residual(x):
        s=ver.normal(x)/ver.cdf(x);u=x+s
        return m*m*(1-s*u)-v*u*u
    assert residual(lo)>0>residual(hi)
    for _ in range(45):
        mid=(lo+hi)/2;rr=residual(mid)
        if rr>0:lo=mid
        elif rr<0:hi=mid
        else:break
    t=lo.union(hi);s=ver.normal(t)/ver.cdf(t);beta=(t+s)/m
    l=t*beta-m/2;g=(1-beta*beta)/2
    J=(2*ver.cdf(t)/beta).log()+(1-t*s-v)/2-m*m/4
    assert g<0
    return (m,v,m*m+v,l,g,J)
@lru_cache(120000)
def try_par(e,q,p):
    l,g,J,a,t,M=one(float(e),float(p))
    z=solve(float(q),float(e),M,[float(e),float(e),l,g])
    return tuple(A(float(x)) for x in (*z[:3],min(z[-1],-1.e-15)))
def rectangle(a,b,l,r,p,depth):
    assert depth<70
    q=(l+r)/2;e=(a+b)/2;tr=try_par(e,q,p);par=prm(a,p)
    x=rat(q);br=box(l,r)
    def ec(v):
        return -2*tr[2]*v[0]-2*tr[3]*v[2]-2*v[-1]
    delta=ec(prm(b,p))-ec(par)
    mid=ver.upper(x,par,tr,False,1)[0]+max(A(0),delta.upper())
    if mid.is_finite() and mid<0:
        try:out=mid+abs(ver.upper(br,par,tr,False,2)[1])*rat((r-l)/2)
        except (ArithmeticError,ZeroDivisionError,ValueError):out=A("nan")
        if out.is_finite() and out<0:
            return [(p,a,b,l,r,*[repr(float(y.mid())) for y in tr],math.nextafter(float(out.upper()),math.inf))]
    if mid.is_finite() and mid>=0:
        if a==b:raise ArithmeticError('fixed depth with failing trial',a,l,r,p)
        return rectangle(a,e,l,r,p,depth+1)+rectangle(e,b,l,r,p,depth+1)
    return rectangle(a,b,l,q,p,depth+1)+rectangle(a,b,q,r,p,depth+1)
def middle(task):return rectangle(*task,0)
def cuts(a,b,step):
    n=max(1,math.ceil((b-a)/step));return [a+(b-a)*i/n for i in range(n+1)]
def middles():
    jobs=[]
    for av,bv,pv in BANDS:
        a,b,p=map(F,(av,bv,pv))
        es=cuts(a,b,F('.004'));qs=cuts(F('.1'),F('.998'),F('.008'))
        jobs.extend((x,y,l,r,p) for x,y in zip(es,es[1:]) for l,r in zip(qs,qs[1:]))
    with (P/'middle.csv').open('w') as file,Pool(int(os.getenv('COVER_THREADS',4))) as pool:
        w=csv.writer(file);w.writerow('epsilon,e_lo,e_hi,q_lo,q_hi,z_plus,z_minus,l,g,upper'.split(','))
        area={};count={};top={}
        for i,rr in enumerate(pool.imap(middle,jobs,chunksize=3)):
            for z in rr:
                p,a,b,l,r=z[:5];area[p]=area.get(p,0)+(b-a)*(r-l)
                count[p]=count.get(p,0)+1;top[p]=max(top.get(p,-math.inf),z[-1]);w.writerow(z)
    for x,y,s in BANDS:
        a,b,p=map(F,(x,y,s));assert area[p]==(b-a)*F('.898') and top[p]<0
        print('middle',s,x,y,count[p],top[p],flush=True)
def curve(t,p):
    s=ver.normal(t)/ver.cdf(t);u=t+s;V=1-u*s
    m=2*(2-p)/(1+(1+4*(2-p)*V/(u*u)).sqrt());v=2-m-p;e=m/2
    beta=u/m;g=(1-beta*beta)/2;l=t*beta-e
    J=(2*ver.cdf(t)/beta).log()+(1-t*s-v)/2-e*e
    return m,v,m*m+v,l,g,J
def trial(q,par,num):
    m,v,M,l,g,J=par;e=m/2
    q=S([q,1],prec=num);a=e*v/(2-v);z=e-1
    l=l+(A('.54')-A('.8')*(e-A('.70')))*q*q;g=g+z*q*q
    return (ver.log2+ver.entropy((1+q)/2)
         +ver.calc_row(e+a*q+z*q*q,q,l,g,num)+ver.calc_row(e-a*q+z*q*q,-q,l,g,num)
         -2*l*m-2*g*M-2*J)
def center_cell(l,r,p):
    t=S([box(l,r),1],prec=3);D=curve(t,rat(p));m,v,M,h,g,J=D;e=m/2
    dde=(2*J[2]*e[1]-2*e[2]*J[1])/e[1]**3
    if not e[1]>0 or not dde<0:return None
    par=tuple(x[0] for x in D)
    if not par[4]<0:return None
    c2= -par[1]*rat(p)*(2-par[1]+par[0])/(2*(2-par[1]))
    h=rat('.1');z=trial(A(0),par,10)
    # Upper quadratic eigenvalue at zero is explicit. Include it only if needed to dominate higher terms.
    T=z[4]+sum(z[k].upper().max(A(0))*h**(k-4) for k in [6,8])
    if not T<0 and not c2+h*h*T.upper().max(A(0))<0:return None
    cap=A(0)
    for i in range(8):
        qq=box(F(i,80),F(i+1,80))
        val=trial(qq,par,11)[10]
        if not val.is_finite():return None
        cap=cap.max(val.upper())
        if not c2+h*h*(T+cap*h**6).upper().max(A(0))<0:return None
    return float((c2+h*h*(T+cap*h**6).upper().max(A(0))).upper()),float(dde.upper())
def centers_job(task):
    l,r,p=task
    try:z=center_cell(l,r,p)
    except (ArithmeticError,ValueError,ZeroDivisionError):z=None
    if z is not None:return [(p,l,r,*z)]
    if r-l<F('1e-7'):raise ArithmeticError(task)
    q=(l+r)/2
    return centers_job((l,q,p))+centers_job((q,r,p))
def centers():
    ranges={}
    jobs=[]
    for av,bv,pv in BANDS:
        a,b,p=map(F,(av,bv,pv))
        ta=F(math.floor(100000*sep(a,p)),100000);tb=F(math.ceil(100000*sep(b,p)),100000)
        assert curve(rat(ta),rat(p))[0]<2*rat(a) and curve(rat(tb),rat(p))[0]>2*rat(b)
        ranges[p]=(ta,tb);ts=cuts(ta,tb,F('.004'));jobs.extend((l,r,p) for l,r in zip(ts,ts[1:]))
    counts={};top={};der={};edges={}
    with (P/'center.csv').open('w') as f,Pool(int(os.getenv('COVER_THREADS',4))) as pool:
        w=csv.writer(f);w.writerow(['epsilon','t_lo','t_hi','upper_excess_per_q2','Jee_upper'])
        for rr in pool.imap(centers_job,jobs,chunksize=1):
            for z in rr:
                p,l,r,B,dd=z;assert l==edges.get(p,ranges[p][0]);edges[p]=r;w.writerow(z)
                top[p]=max(top.get(p,-math.inf),B);der[p]=max(der.get(p,-math.inf),dd);counts[p]=counts.get(p,0)+1
    for a,b,s in BANDS:
        p=F(s);assert edges[p]==ranges[p][1] and top[p]<0 and der[p]<0
        # Concavity in e bounds the Hamming tail by the smaller endpoint rate.
        tail=min(prm(F(a),p)[-1].lower(),prm(F(b),p)[-1].lower())-ver.entropy(rat('.001'))
        assert tail>0
        print('center, tail',s,a,b,counts[p],top[p],der[p],tail,flush=True)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='middle':middles()
    elif sys.argv[1]=='center':centers()
    else:raise ValueError('choose center or middle')
