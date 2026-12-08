"""Interval data for positive-margin isolation and finite-radius pruning."""
from pathlib import Path
import sys
from decimal import Decimal as D
sys.dont_write_bytecode=True
PTH=Path(__file__).absolute().parent
sys.path.insert(0,str(PTH.parent/'field'))
from interval_normal import Interval as I,_density,_normal_cdf
P=I.point
def one(e,b,slack):
    e,b,slack=map(P,(e,b,slack))
    m=2*e;v=2-m-slack;M=m.square()+v
    def uv(t):
        s=_density(t)/_normal_cdf(t);u=t+s
        return u,1-s*u
    def gap(t):
        u,V=uv(t)
        return V-v*(u/(m-b)).square()
    lo,hi=D('.7'),D('3')
    assert gap(P(lo)).lower>0>gap(P(hi)).upper
    for _ in range(86):
        mid=(lo+hi)/2;r=gap(P(mid))
        if r.lower>0:lo=mid
        elif r.upper<0:hi=mid
        else:raise ArithmeticError('shape sign not separated')
    t=I(lo,hi);a=(uv(t)[0]/(m-b)).square();k=b*a+t*a.sqrt()
    lam,g=k-e,(1-a)/2
    J=P(2).ln()-e.square()-a.ln()/2+k.square()/(2*a)+_normal_cdf(t).ln()-lam*m-g*M
    assert g.upper<0
    return m,v,M,lam,g,J
def entropy(d):return -d*d.ln()-(1-d)*(1-d).ln()
def radius_slack(b,d):
    d,b=map(P,(d,b))
    return b.square()/16-entropy(d)-d*P(2).ln()
def rad(b):
    lo,hi=D('1e-10'),D('.01')
    assert radius_slack(b,lo).lower>0>radius_slack(b,hi).upper
    for _ in range(66):
        mid=(lo+hi)/2;v=radius_slack(b,mid)
        if v.lower>0:lo=mid
        elif v.upper<0:hi=mid
        else:raise ArithmeticError
    return lo,hi
