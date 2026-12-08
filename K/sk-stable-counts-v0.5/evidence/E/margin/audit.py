"""[구간산술 인증] Independent Simpson quadrature with a fourth derivative remainder."""
import csv,math
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
base=Path(__file__).absolute().parent
unit=10**38
def ceil(n,d):return -((-n)//d)
class Box:
    def __init__(self,a,b=None):
        if b is None:
            z=F(a);self.a=z.numerator*unit//z.denominator;self.b=ceil(z.numerator*unit,z.denominator)
        else:self.a=a;self.b=b
        assert self.a<=self.b
    def __add__(s,x):
        x=asbox(x);return Box(s.a+x.a,s.b+x.b)
    __radd__=__add__
    def __neg__(s):return Box(-s.b,-s.a)
    def __sub__(s,x):return s+-asbox(x)
    def __rsub__(s,x):return asbox(x)+-s
    def __mul__(s,x):
        x=asbox(x);v=[u*w for u in (s.a,s.b) for w in (x.a,x.b)]
        return Box(min(v)//unit,ceil(max(v),unit))
    __rmul__=__mul__
    def __truediv__(s,x):
        x=asbox(x);assert x.a>0;return s*Box(unit*unit//x.b,ceil(unit*unit,x.a))
    def __rtruediv__(s,x):return asbox(x)/s
    def mono(s,fn):
        with localcontext() as c:
            c.prec=70
            low=fn(D(s.a)/D(unit)); high=fn(D(s.b)/D(unit))
            return Box(int((low*unit).to_integral_value(rounding='ROUND_FLOOR'))-1,
                       int((high*unit).to_integral_value(rounding='ROUND_CEILING'))+1)
    def sqrt(s):return Box(math.isqrt(s.a*unit),math.isqrt(s.b*unit)+1)
    def ends(s):
        with localcontext() as c:
            c.prec=65
            return [format(D(k)/D(unit),'f') for k in (s.a,s.b)]
def asbox(x):return x if isinstance(x,Box) else Box(x)
def atan(inv):
    t=F(1,inv)
    v=sum((-1)**k*t**(2*k+1)/(2*k+1) for k in range(36))
    return Box(Box(v).a,Box(v+t**73/73).b)
normal=1/(2*(16*atan(5)-4*atan(239))).sqrt()
def density_raw(x):return ((-x*x)/2).mono(D.exp)
@lru_cache(None)
def cdf(y):
    # All requested scalar endpoints lie in (0,2).
    x=Box(y);assert x.a>=0 and x.b<=2*unit
    n=1024;step=x/n
    total=Box(1)+density_raw(x)
    for j in range(1,n):
        total=total+(4 if j%2 else 2)*density_raw(step*j)
    # |(exp(-x^2/2))''''| <= x^4+6x^2+3 <=43.
    error=(43*x*x*x*x*x/(180*n**4)).b
    return Box('.5')+normal*(step*total/3+Box(-error,error))
def properties(x):
    l,h=(F(i,unit) for i in (x.a,x.b))
    cf=Box(cdf(l).a,cdf(h).b)
    s=normal*density_raw(x)/cf
    return s,1-s*(s+x),(2*cf).mono(D.ln)+s*s/2
def normal_float(x):
    cf=math.erfc(-x/math.sqrt(2))/2;s=math.exp(-x*x/2)/(math.sqrt(2*math.pi)*cf)
    return s,1-s*(s+x),math.log(2*cf)+s*s/2
def bracket(mode,energy='0'):
    E=float(energy);lo=.1;hi=1.6
    def expr(x,fun,e):
        s,v,g=fun(x)
        if mode=='variance':return v-2+2*e
        if mode=='axis':return x+s+v-2
        return g-(1-v/2)*(1-v/2)
    for _ in range(60):
        mid=(lo+hi)/2
        if expr(mid,normal_float,E)>0:hi=mid
        else:lo=mid
    point=F(str((lo+hi)/2));radius=F(1,10**10)
    a,b=Box(point-radius),Box(point+radius)
    assert expr(a,properties,Box(energy)).b<0<expr(b,properties,Box(energy)).a
    return Box(a.a,b.b)
if __name__=='__main__':
    rows=list(csv.DictReader((base/'certified.csv').open()))
    with (base/'independent.csv').open('w') as f:
        out=csv.writer(f);out.writerow(('e','t_lo','t_hi','b_lo','b_hi','raw_lo','raw_hi'))
        for row in rows:
            e=row['e'];E=Box(e);t=bracket('variance',e);s,_,g=properties(t)
            b=2*E-t-s;raw=g-E*E
            for q,key in ((b,'b'),(raw,'raw')):
                l,h=map(D,q.ends())
                assert l<=D(row[key+'_lo'])<=D(row[key+'_hi'])<=h
            # A slightly lower margin corresponds to t slightly larger.
            st,vt,gt=properties(t+Box('.001'))
            assert (2*E+vt-2).a>0 and (gt-E*E-raw).a>0 and (b-2*E+t+Box('.001')+st).a>0
            out.writerow([e,*t.ends(),*b.ends(),*raw.ends()])
    tc=bracket('axis');s,_,_=properties(tc);ec=(tc+s)/2
    tx=bracket('endpoint');_,v,_=properties(tx);ex=1-v/2
    assert ex.a>Box('.718728').b and ex.b<Box('.718729').a
    print('[구간산술 인증] Simpson normal integral, 17 independent brackets; all stricter published-primitive enclosures contained.')
    print('[구간산술 인증] transition',ec.ends(),'end',ex.ends(),'FAIL shifted feasibility and endpoint > .718729')
