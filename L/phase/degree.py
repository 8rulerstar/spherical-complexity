"""Whole-interval positivity checks, independently derived from the phase criterion."""
from csv import DictWriter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from time import perf_counter

from intervals import iv, interval, cover, signed_bisect, decimal_bounds


def boundary_eq(p,x):
    # 4p(1+x)^2 T_p(x).
    return 2*p*(1+x)**2*(1+x).log() - x*(2*p+3*p*x+2*x**2)


def root(p):
    left=F(p-3)
    right=2*p
    while boundary_eq(p,iv(right)).positive():
        right+=2*p
    return signed_bisect(lambda x:boundary_eq(p,x),left,right,109)


def outer(p,x):
    # Long division of (1+3x/2+x²/p)/(1+x).
    return iv(1)+x/p+(p-2)*x/(2*p*(1+x))


def support(p,u,w):
    # p Q = sqrt(u) -(p-1)sqrt(W)/(1+W) + the strictly positive correction.
    a,b=u.sqrt(),w.sqrt()
    return (a-(p-1)*b/(1+w)+(p-2)*(a+b)/(2*(1+u)*(1+w)))/p


@lru_cache(maxsize=200)
def quadrature(p,m,upper):
    k=p-2
    if upper:
        return [(iv(F(j,m))**k, 1 if j in (0,m) else 2) for j in range(m+1)]
    return [(iv(F(2*j+1,2*m))**k, 2) for j in range(m)]


def integral(p,u,upper=False):
    # Convexity of x->sqrt(1+(p-1)u*x^(p-2)) gives midpoint lower,
    # trapezoid upper. Do not use chords interpolated in x^(p-2).
    m=64
    total=iv()
    for x,weight in quadrature(p,m,upper):
        total+=weight*(1+(p-1)*u*x).sqrt()
    return total/(2*m)


def polynomial_product(*factors):
    result=[1]
    for poly in factors:
        following=[0]*(len(result)+len(poly)-1)
        for i,a in enumerate(result):
            for j,b in enumerate(poly):
                following[i+j]+=a*b
        result=following
    return result


def polynomial_sum(*terms):
    return [sum(seq[i] for seq in terms if i<len(seq)) for i in range(max(map(len,terms)))]


def derivative_identity(p):
    # 4p(1+u)^3 T'(u); clearing the log derivative leaves an integer polynomial.
    mul, add=polynomial_product,polynomial_sum
    numerator=[0,2*p,3*p,2]
    derivative=[(i+1)*n for i,n in enumerate(numerator[1:])]
    values=add(mul([2*p],[1,1],[1,1]),mul([-1],[1,1],derivative),mul([2],numerator))
    assert values==[0,0,2*(p-3),-2]
    return values


def inner_identity(p):
    # Exact polynomial coefficients in x = sqrt(1+(p-1)u),
    # in increasing order. This checks the ODE source all the way to u=0.
    k=p-2
    mul,add=polynomial_product,polynomial_sum
    # Multiply 1/x-j0-ku j0' by 2x(x²+k)².
    lhs=add(mul([2],[k,0,1],[k,0,1]),
            mul([0,-1],[2*k+1,0,1],[k,0,1]),
            mul([0,k*(k+1)],[-1,0,1]))
    rhs=mul([-1,1],[-1,1],[k,-1],[2*k,k,1])
    assert lhs==rhs and k>=2
    # Interior x=1+(k-1)t, 0<t<1. After dividing by
    # t²(1-t) the source numerator has strictly positive coefficients.
    factors=[(k-1)**3 * a for a in (1+3*k, (2+k)*(k-1),(k-1)**2)]
    assert all(v>0 for v in factors)
    # For u=p-3 exactly, x=k; the integrated source is positive at that endpoint.
    assert 1+(p-1)*(p-3)==k*k

    # Check f_m-f_i=2x(k-x)(x-1)^2 / [p(k+px²)] by clearing denominators.
    # Set U=x²-1, D=k+1 so u=U/D.
    U=[-1,0,1]
    D=[k+1]
    onepu=add(D,U)
    twopu=add(mul([2],D),U)
    two_pu=add(mul([2],D),mul([p],U))
    den=mul([2*p],D,onepu,two_pu)
    fm=mul(D,two_pu,add(mul([0,4],onepu),mul([k],twopu)))
    fi=mul(twopu,add(mul([2*p],D,D),mul([p*(p+2)],U,D),mul([4*(p-1)],U,U)))
    diff=add(fm,mul([-1],fi))
    rhs=mul(den,[0,2],[k,-1],[-1,1],[-1,1])
    lhs=mul(diff,[p],[k,0,p])
    assert lhs==rhs


class Refuted(Exception):
    pass


def outer_box(p,w,a,b,delta,leaves,margin):
    y=interval(a,b)
    q=support(p,y,w)
    if (q-delta).positive():
        leaves.append((a,b))
        margin['support']+=1
        return
    # Both L and f_o are increasing; use point values on the proper end.
    val=integral(p,iv(a))-outer(p,iv(b))
    if (val-delta).positive():
        leaves.append((a,b))
        margin['integral']+=1
        return
    # The same verifier also looks for a refutation, by two UPPER
    # bounds evaluated at a single admissible point.
    z=iv(a)
    if z.hi <= w.lo and (support(p,z,w)-delta).negative() and (integral(p,z,True)-outer(p,z)-delta).negative():
        raise Refuted((str(a),decimal_bounds(support(p,z,w),13),
                      decimal_bounds(integral(p,z,True)-outer(p,z),13)))
    assert b-a>F(1,2**25),'Could neither certify nor refute.'
    mid=(a+b)/2
    outer_box(p,w,a,mid,delta,leaves,margin)
    outer_box(p,w,mid,b,delta,leaves,margin)


def check_degree(p,delta,omit_last=False):
    assert 4<=p<=99
    derivative_identity(p)
    inner_identity(p)
    a,b=root(p)
    w=interval(a,b)
    assert (w-(p-3)).positive()
    crit=p/(p+2*w)
    xmin=F(p-3)
    # Use two initial boxes so that the omission test retains a nonempty partial cover.
    mid=(xmin+b)/2
    boxes=[(xmin,mid),(mid,b)]
    if omit_last:
        boxes=boxes[:-1]
    leaves=[]
    stats={'integral':0,'support':0}
    for left,right in boxes:
        outer_box(p,w,left,right,delta,leaves,stats)
    valid=cover(leaves,xmin,b)
    return valid,crit,stats


def run():
    start=perf_counter()
    special=derivative_identity(3)
    assert special==[0,0,0,-2]  # T_3(0)=0 and T_3 is strictly decreasing.
    rows=[]
    for p in range(4,100):
        ok,c,stats=check_degree(p,iv())
        assert ok
        lo,hi=decimal_bounds(c,27)
        rows.append({'p':p,'critical_c_lower':lo,'critical_c_upper':hi,
                     'integral_boxes':stats['integral'],'support_boxes':stats['support']})
    assert len(rows)==96 and {v['p'] for v in rows}==set(range(4,100))
    normal_seconds=perf_counter()-start
    try:
        check_degree(4,iv('.20'))
    except Refuted as exc:
        witness=exc.args[0]
    else:
        raise AssertionError('The changed threshold should be false.')
    ok,_,stats=check_degree(4,iv(),omit_last=True)
    assert not ok and stats['integral']+stats['support']>0
    path=Path(__file__).resolve().with_name('degree-results.csv')
    with path.open('w',newline='') as out:
        writer=DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return {'p3':'T_3 strictly negative for positive u','degrees':len(rows),'seconds':perf_counter()-start,'normal_seconds':normal_seconds,
            'midpoint_boxes':sum(v['integral_boxes'] for v in rows),
            'support_boxes':sum(v['support_boxes'] for v in rows),'changed_threshold':witness,
            'omitted_p4_second_half':'rejected with nonempty partial cover'}


if __name__=='__main__':
    assert __debug__
    print(run())
