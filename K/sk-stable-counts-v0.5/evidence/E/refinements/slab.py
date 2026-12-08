"""Two-dimensional outward overlap cover for the four-moment prescription across contact."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import math,csv
import certify as f
A=f.A
@lru_cache(None)
def shape(e):
    m=2*float(e); c=(2-m)/m**2
    lo,hi=1.,3.
    for _ in range(55):
        z=(lo+hi)/2;s=math.exp(-z*z/2)/math.sqrt(2*math.pi)/(.5*math.erfc(-z/math.sqrt(2)));u=z+s
        if (1-s*u)/u**2>c:lo=z
        else:hi=z
    trial=A((lo+hi)/2);l=(trial-A('1e-13')).lower();h=(trial+A('1e-13')).upper();m0=2*rat(e)
    def sign(x):
        g=f.normal(x)/f.cdf(x);u=x+g
        return (1-g*u)/(u*u)-(2-m0)/(m0*m0)
    assert sign(l)>0>sign(h)
    return l.union(h)
def rat(e):return A(e.numerator)/e.denominator
@lru_cache(None)
def range_params(a,b):
    e=rat(a).union(rat(b));m=2*e;v=2-m;M=m*m+v;t=shape(a).union(shape(b));u=t+f.normal(t)/f.cdf(t);B=u/m;lam=t*B-e;g=(1-B*B)/2
    J=(2*f.cdf(t)).log()-B.log()+(1-t*f.normal(t)/f.cdf(t)-v)/2-e*e
    raw=f.normal_integrals(t/B,1/B,f.d,6);x=[r/raw[0] for r in raw]
    # Derivative in e of E[((X-d)^2-h)^2]. The canonical moments are X-d,(X-d)^2.
    V=x[2]-x[1]*x[1];C=x[3]-x[2]*x[1];T=x[4]-x[2]*x[2];det=V*T-C*C
    slope=8*e-2-4*f.d
    h1=(2*T-C*slope)/det;h2=(V*slope-2*C)/det
    Y=x[4]-2*f.h*x[2]+f.h*f.h
    Yp=(x[5]-2*f.h*x[3]+f.h*f.h*x[1]-x[1]*Y)*h1+(x[6]-2*f.h*x[4]+f.h*f.h*x[2]-x[2]*Y)*h2
    assert det>0
    return (m,v,M,lam,g,J),Y,Yp

def solve(low,high):
    rows=[r for r in csv.DictReader((f.D/'trials.csv').open()) if r['e']=='0.7457'];assert len(rows)==500
    co=[A(rows[2][k]) for k in ('z2','l2','g2')];out=[]
    def node(a,b,x,y,i,depth=0):
        ep=(a+b)/2;qm=(x+y)/2;q=rat(qm);box=rat(x).union(rat(y));pr,Y,YP=range_params(a,b);pp,Y0,_=range_params(ep,ep)
        e=pr[0]/2
        if i is None:
            ans=f.central(box,pr,co)[4];typ='central'
        else:
            tr=[A(rows[i][c]) for c in ('a','b','l','g')]
            E=(e-rat(ep));der=-4*(tr[2]-pr[3])-2*(tr[3]-pr[4])*(8*e-2)
            def calc(plus):
                fun=(lambda center,o:f.full(center,pp,tr,Y0,o)) if plus else (lambda center,o:f.upper(center,pp,tr,False,o))
                t=fun(q,1)[0]+fun(box,2)[1]*(box-q)+(der+2*f.k*YP if plus else der)*E
                return t
            try:
                ans=calc(False);typ='base'
                if not ans<0 and F('.64')<qm<F('.87'):
                    ans=calc(True);typ='four'
            except (ArithmeticError,ValueError):ans=A('nan')
        if ans.is_finite() and ans<0:
            out.append((a,b,x,y,typ,float(ans.upper())));return
        if depth>27:raise RuntimeError((a,b,x,y,typ))
        if (y-x)<(b-a)*(4 if i is None else 2):
            node(a,ep,x,y,i,depth+1);node(ep,b,x,y,i,depth+1)
        else:
            node(a,b,x,qm,i,depth+1);node(a,b,qm,y,i,depth+1)
    node(low,high,F(0),F('.1'),None)
    for j in range(50,499):node(low,high,F(2*j,1000),F(2*j+2,1000),j)
    assert sum((b-a)*(y-x) for a,b,x,y,_,_ in out)==(high-low)*F('.998')
    assert range_params(low,high)[0][-1]>f.entropy(A('.001'))
    q=A('.749');r=rows[374];tr=[A(r[k]) for k in ('a','b','l','g')];p,yy,_=range_params(high,high)
    proper=f.full(q,p,tr,yy,1)[0];tr[0]+=A('.1');bad=f.full(q,p,tr,yy,1)[0];assert proper<0<bad
    with (f.D/'slab-panels.csv').open('w') as dest:
        w=csv.writer(dest);w.writerow(('energy_lo','energy_hi','overlap_lo','overlap_hi','method','upper_display'));w.writerows(out)
    print('[구간산술 인증]',str(low),str(high),'panels',len(out),{t:sum(r[4]==t for r in out) for t in ('central','base','four')},'largest',max(r[-1] for r in out),'FAIL displaced',bad,flush=True)
if __name__=='__main__':solve(F('.74564'),F('.74574'))
