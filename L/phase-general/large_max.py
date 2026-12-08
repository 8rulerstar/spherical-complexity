"""Continuum test of the limiting maxima coefficient for every integer degree >=100."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'phase'))
from intervals import I,iv,interval,SCALE,decimal_bounds


@lru_cache(maxsize=8192)
def exp_minus_point(k):
    assert 0<=k<=64*SCALE
    if k==0:
        return iv(1)
    z=I(k,k)/128
    term=iv(1)
    partial=iv(1)
    for j in range(1,23):
        term=term*z/j
        partial+=term if j%2==0 else -term
    # The even terminating sum is an upper, the following odd sum a lower.
    lower=partial-term*z/23
    return I(lower.lo,partial.hi)**128


def exp_minus(x):
    assert x.lo>=0
    return I(exp_minus_point(x.hi).lo,exp_minus_point(x.lo).hi)


@lru_cache(maxsize=8192)
def exprel_point(k):
    if k==0:
        return iv(1)
    z=I(k,k)
    return (1-exp_minus(z))/z


def exprel(z):
    return I(exprel_point(z.hi).lo,exprel_point(z.lo).hi)


@lru_cache(maxsize=8192)
def logrel_point(k):
    if k==0:
        return iv(1)
    z=I(k,k)
    return -(1-z).log()/z


def logrel(z):
    return I(logrel_point(z.lo).lo,logrel_point(z.hi).hi)


def coefficient(a,t,scale):
    # p=1/t, a=p(1-q²); handles t=0 and a=0 by continuous extension.
    z=a*t
    x=1-z
    beta=logrel(z)
    h=exp_minus(a*(iv('0.5')-2*t)*beta)
    gamma=(iv('.5')-t)*beta
    r=gamma*exprel(a*gamma)
    v=r-t*h/2
    alpha=-(1-t)*(1-5*t)/4
    # r=R/p, v=U/p. The two leading cubic terms are combined before enclosing.
    return (-x*r**3/3-3*t*r**2+x*r*t**2*h**2/4+t**3/(1+x)
            +t*t*((1+h)*r-t*h)+4*x*t*v**2/(1+x)
            +scale*h*(alpha+x*v)**2/(1+x*x*h))


def covers(leaves):
    # Sweep the actual returned rectangles. Area alone would not detect a
    # simultaneous omitted region and overlapping region of equal size.
    edges=sorted({x for a,b,_,_,_ in leaves for x in (a,b)})
    if not edges or edges[0]!=0 or edges[-1]!=40:
        return False
    for a,b in zip(edges,edges[1:]):
        intervals=sorted((c,d) for aa,bb,c,d,_ in leaves if aa<=a and bb>=b)
        if (not intervals or intervals[0][0]!=0 or intervals[-1][1]!=F(1,100)
            or any(c>=d for c,d in intervals)
            or any(d!=e for (_,d),(e,_) in zip(intervals,intervals[1:]))):
            return False
    return True


def audit(scale=1):
    leaves=[]
    stack=[(F(0),F(40),F(0),F(1,100))]
    while stack:
        a,b,c,d=stack.pop()
        upper=coefficient(interval(a,b),interval(c,d),scale)
        if upper.negative():
            leaves.append((a,b,c,d,upper.hi))
            continue
        # Actual failure witness, if a midpoint gives positive sign.
        mid=(a+b)/2; mt=(c+d)/2
        point=coefficient(iv(mid),iv(mt),scale)
        if point.positive():
            return False,(str(mid),str(mt),decimal_bounds(point,14))
        if (b-a)/40 >= (d-c)*100:
            stack.extend([(a,mid,c,d),(mid,b,c,d)])
        else:
            stack.extend([(a,b,c,mt),(a,b,mt,d)])
        assert (b-a)>F(1,2**17) or d-c>F(1,2**20)
    assert sum((b-a)*(d-c) for a,b,c,d,_ in leaves)==F(2,5)
    assert covers(leaves) and not covers(leaves[:len(leaves)//2]+leaves[len(leaves)//2+1:])
    peak=max(row[-1] for row in leaves)
    return True,(len(leaves),decimal_bounds(I(peak,peak),17))


def main():
    # a>=40: a³ exp(-.48a) <= 40³ exp(-19.2) < .001.
    assert sum(F(96,5)**i/factorial(i) for i in range(42))>64000000
    ok,data=audit()
    assert ok
    bad,witness=audit(4)
    assert not bad
    from obstruction import cubic
    for p in [100,101,200,1000]:
        alpha=-F((p-1)*(p-5),4*p)
        # Test at both an exact rational q and a non-grid point in a.
        for j in [1,2,8]:
            q=1-F(j,p)
            x=q*q
            a=p*(1-x)
            exact=cubic(p,q,alpha)/p**3
            enclosure=coefficient(iv(a),iv(F(1,p)),1)
            assert F(enclosure.lo,SCALE)<=exact<=F(enclosure.hi,SCALE)
    print('12 direct rational evaluations enclosed by compactified checker.')
    out={'boxes':data[0],'largest_enclosed_upper':data[1],
         'mutant_witness_at_a_t_and_value':witness, 'omitted_rectangle':'rejected'}
    print(out,flush=True)
    Path(__file__).with_name('large-max.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    main()
