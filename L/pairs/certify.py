"""Independent closed-domain certificate of the spherical 2+6 overlap tests."""
import json
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from identities import verify as check_polynomial_identity
from fixed import BITS, I, Interval, UNIT, atanh_ratio, log_pos

ROOT = Path(__file__).resolve().parent
ZERO, ONE = I(0), I(1)
# The four coefficients of V(x)-1 are in increasing order, starting at x^1.
LV = [I(F(k,256)) for k in (207,207,81,81)]
V = [ONE]+LV
W = [I(2)]+LV
D = [I(k) for k in (23,18,63,77,18,9)]
G = I(F(7,20)).sqrt()
B = I(F(52,5))
A = I(F(16,5))
b = I(F(3,10))
AC = I(F(23,16))
SQRT_B = B.sqrt()
HALF = F(1,2)


def horner(coeff, x):
    value = coeff[-1]
    for t in coeff[-2::-1]:
        value = t + x*value
    return value


def conv(a,b):
    coeff = [ZERO]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            coeff[i+j] = coeff[i+j] + u*v
    return coeff


def minus(p,q):
    size = max(len(p),len(q))
    return [(p[i] if i<len(p) else ZERO)-(q[i] if i<len(q) else ZERO) for i in range(size)]


def energy_at_edge(a):
    return (4*G*a+2*SQRT_B)/6


def numerator(y,z):
    a, h, w = y.sq()*F(90,7), y*z, z.sq()
    return [a, a, 6*a-120*h+w*F(230,3), a+60*w, a+30*w]


def regular(y,z):
    n = numerator(y,z)
    def R(x):
        ratio = horner(LV,x)/horner(W,x)
        return horner(n,x)/horner(D,x)-ratio*atanh_ratio(x*ratio)
    return R


def quartic(E):
    """Exact zero constant after combining rational terms; no Taylor derivative."""
    y = G*AC
    n = numerator(y,E-y)
    combined = minus(conv(n,W), conv(LV,D))
    assert combined[0].lo <= 0 <= combined[0].hi
    assert 2*F(90,7)*F(7,20)*F(23,16)**2-F(207,256)*23 == 0
    def full(x):
        ratio = horner(LV,x)/horner(W,x)
        remainder = x*ratio*ratio.sq()*atanh_ratio(x*ratio,start=1)
        return horner(combined[1:],x)/(horner(D,x)*horner(W,x))-remainder
    return full


def derivative_coefficients(coeffs):
    return [i*u for i,u in enumerate(coeffs) if i]


def neg_derivative(y,z):
    n = numerator(y,z)
    np, dp = derivative_coefficients(n), derivative_coefficients(D)
    vp = derivative_coefficients(V)
    def neg(x):
        n0,d0,v0 = horner(n,x),horner(D,x),horner(V,x)
        ratio = horner(LV,x)/horner(W,x)
        return -(horner(np,x)*d0-n0*horner(dp,x))/d0.sq()+horner(vp,x)/(2*x*v0)-ratio*atanh_ratio(x*ratio)/x
    return neg


def deflate_at_right(poly):
    # If P(1)=0, these partial sums are the exact coefficients of P(x)/(1-x).
    s = ZERO
    answer = []
    for term in poly[:-1]:
        s = s+term
        answer.append(s)
    residual = s+poly[-1]
    assert residual.lo <= 0 <= residual.hi
    return answer


def right_edge(a):
    y = G*a
    n = numerator(y,(SQRT_B-y)/3)
    n1, d1, v1 = sum(n), sum(D), sum(V)
    # This is (Delta(x)-Delta(1))/(1-x); Delta(1)=0 at this exact mark.
    m = deflate_at_right(minus([ZERO]+[v*d1 for v in n],[n1*d for d in D]))
    lv_right = deflate_at_right(minus([v1],V))
    def divided(x):
        ratio = horner(lv_right,x)/(v1+horner(V,x))
        return horner(m,x)/(horner(D,x)*d1) + ratio*atanh_ratio((1-x)*ratio)
    return divided


def left_root():
    # Use completion of the square in (E,r), independent of the a-root formula.
    variance = A+B
    r = 2*SQRT_B
    E_mid, v = A*r/variance, 1-A.sq()/variance
    centre_rate = 1+log_pos(B/A)/2-r.sq()/(2*variance)
    half_width = (2*v*centre_rate).sqrt()
    e = E_mid-half_width
    a = (6*e-r)/(4*G)
    assert a.lo > I(".68602396063125").hi and a.hi < I(".68602396063127").lo
    return a


class FalseClaim(Exception):
    pass


def exact_partition(cells, lo, hi):
    ordered = sorted(cells)
    if not ordered or ordered[0][0]!=lo or ordered[-1][1]!=hi:
        raise ValueError("A boundary interval is missing")
    for l,r,_ in ordered:
        if not l<r:
            raise ValueError("Interval of nonpositive length")
    if any(s[1]!=t[0] for s,t in zip(ordered,ordered[1:])):
        raise ValueError("Interior gap or overlapping leaves")


def cover(test, domain):
    """A negative residual certifies a closed interval; a positive point rejects it."""
    left,right=domain
    stack = [(left+(right-left)*i/8,left+(right-left)*(i+1)/8) for i in range(8)]
    leaves = []
    while stack:
        a,b = stack.pop()
        bounds = test(I(a,b))
        if bounds.hi < 0:
            leaves.append((a,b,bounds.hi))
            continue
        mid = (a+b)/2
        at_mid = test(I(mid))
        if at_mid.lo>0:
            raise FalseClaim(mid,at_mid.lo)
        assert b-a>F(1,2**42), ("inconclusive",a,b)
        stack.extend([(a,mid),(mid,b)])
    exact_partition(leaves,left,right)
    return sorted(leaves)


def make_tests():
    a = left_root()
    rising = 2*G*B-24*b*G
    Et = AC*(B-16*b*G.sq())/rising
    assert Et.lo>I("1.55794243867969").hi and Et.hi<I("1.55794243867971").lo
    tests=[]
    def add(name,fn,ok,bad,left=0,right=1):
        tests.append((name,fn,F(ok),F(bad),(F(left),F(right))))
    for E,v in [(Et,".05"),(I("1.60"),".008"),(I("1.63"),".008"),(I("1.66"),".008")]:
        name="transition" if E is Et else f"{float(F(E.lo,UNIT)):.2f}"
        add(f"quartic {name}", quartic(E),v,".2")
    # Enclose the positive-rate endpoint independently on the exterior semicircle branch.
    def fixed_rate(E):
        y = G*AC
        t = (6*E-4*y)/SQRT_B
        z = 2/(t+(t.sq()-4).sqrt())
        return (1+log_pos(B/A))/2+z.sq()/2+log_pos(1/z)-AC.sq()/4-(E-y).sq()/(2*b)
    assert energy_at_edge(AC).lo > I("1.64192").hi
    assert fixed_rate(I("1.66853")).lo > 0 and fixed_rate(I("1.66854")).hi < 0
    for edge in ("1.64192","1.66854"):
        add("rectangle E="+edge,quartic(I(edge)),".002",".20")
    add("maxima upper mark", quartic(energy_at_edge(AC)),".018",".20")
    for E,a0 in (("1.60","1.32"),("1.63","1.40"),("1.66","1.42")):
        y = G*I(a0)
        add("radial "+E,regular(y,I(E)-y),".003",".10")
    for E in ("1.60","1.63"):
        y = (6*I(E)-2*SQRT_B)/4
        add("maxima edge "+E,regular(y,I(E)-y),".01",".20")
    # R''(a) on the boundary has a rational positive numerator.
    curvature = [2*G.sq()*z for z in (F(90,7),F(90,7),F(540,7)+40+F(230,27),
                                        F(90,7)+F(20,3),F(90,7)+F(10,3))]
    add("maxima mark curvature", lambda x:-horner(curvature,x)/horner(D,x),".32",".60")
    y=G*a
    R=regular(y,(SQRT_B-y)/3)
    add("left mark x<=.5", lambda x: R(x)/(1-x), ".04","1.0",0,HALF)
    add("left mark derivative",neg_derivative(y,(SQRT_B-y)/3),".10",".22",F(63,64),1)
    M=right_edge(a)
    add("left mark x>=.5", lambda x:M(x)/x, ".04","1.0",HALF,1)
    # The analytic extension of the zero-mark pair quotient also covers the
    # shallow branch via the quadratic dependence of the marks.
    add("zero marks", regular(ZERO,ZERO),".29",".60")
    return tests


def main():
    assert check_polynomial_identity()
    assert not check_polynomial_identity(59)
    print("Cross-multiplied Schur identities passed; wrong 60 to 59 coefficient failed.")
    tests=make_tests()
    ledger={}
    n_all=0
    start=perf_counter()
    for name,fun,good,bad,domain in tests:
        begin=perf_counter()
        def evaluate(threshold):
            return cover(lambda x:fun(x)+I(threshold),domain)
        cells=evaluate(good)
        time_good=perf_counter()-begin
        try:
            evaluate(bad)
        except FalseClaim as ex:
            where, residual=ex.args
        else:
            raise AssertionError("Changed coefficient accepted")
        short=list(cells)
        short.pop(len(short)//2)
        try:
            exact_partition(short,*domain)
        except ValueError as ex:
            gap=str(ex)
        else:
            raise AssertionError("Omitted cell accepted")
        ledger[name]={"margin":str(good),"stronger_false_margin":str(bad),
                      "positive_witness_x":str(where),"witness_lower_units":residual,
                      "removed_cell_test":gap,"seconds_unmutated":round(time_good,6),
                      "cells":[[str(l),str(r),v] for l,r,v in cells]}
        n_all+=len(cells)
        print(f"{name:24s} {len(cells):4d} cells, {time_good:8.4f}s; "
              f"mutated margin {bad} rejected x={where}, residual >= {float(F(residual,UNIT)):.8g}; gap rejected")
    assert len(ledger)==17
    elapsed = perf_counter()-start
    (ROOT/"pair-ledger.json").write_text(json.dumps({"scale_bits":BITS,"elapsed":elapsed,"tests":ledger},indent=1)+"\n")
    print(f"PASS {len(ledger)} inequalities, {n_all} closed cells; 17 shifted-coefficient and 17 omission controls rejected; {elapsed:.3f}s including controls.")


if __name__=="__main__":
    assert __debug__
    main()
