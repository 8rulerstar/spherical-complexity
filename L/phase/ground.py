"""Certify the continuum obstruction by counting curvature roots in Bernstein form."""
from fractions import Fraction as F
from math import comb
from time import perf_counter
from intervals import iv, interval, cover, signed_bisect, decimal_bounds


def xi(x):
    return (7*x*x+3*x**6)/10


def xp(x):
    return (7*x+9*x**5)/5


def curv(x):
    return iv('1.4') + 9*x**4


def linear_data(q):
    h = 1/curv(q).sqrt()
    d = (1-q)/((xp(iv(1))-xp(q))*h)
    return h,d,(h-d)/(1-q)


def contact(q):
    h,d,l = linear_data(q)
    return (xi(iv(1))-xi(q)-(1-q)*xp(q))*l**2 - ((h/d).log()+d/h-1)


def multiply(a, b):
    terms = [iv() for _ in range(len(a)+len(b)-1)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            terms[i+j] += x*y
    return terms


def bernstein(q, c):
    # R(y) = phi^2 (g+c(x-q)^3(1-x)^2)'',  x=q+(1-q)y.
    h,d,_ = linear_data(q)
    width=1-q
    coeff=[9*comb(4,i)*q**(4-i)*width**i for i in range(5)]
    coeff[0]+=iv('1.4')
    for i,v in [(1,6),(2,-24),(3,20)]:
        coeff[i]+=v*c*width**3
    poly=multiply(coeff,multiply([h,d-h],[h,d-h]))
    poly[0]-=1
    assert poly[0].lo <= 0 <= poly[0].hi
    # Analytic identity h^2 xi''(q)=1 holds at every q, not just a contact.
    poly[0]=iv()
    return [sum((poly[i]*comb(k,i)/comb(6,i) for i in range(k+1)),iv())
            for k in range(7)]


def half(b):
    rows = [b]
    while len(rows[-1])>1:
        previous=rows[-1]
        rows.append([(x+y)/2 for x,y in zip(previous,previous[1:])])
    return [r[0] for r in rows],[r[-1] for r in reversed(rows)]


def root_bound(b):
    signs=[]
    for x in b:
        if x.lo == x.hi == 0:
            continue
        assert x.positive() or x.negative()
        signs.append(x.positive())
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def actual_residual(q, c, y):
    # Exact primitive for integral_x^1 (t-x)(xi''-phi^-2) dt.
    h,d,l=linear_data(q)
    x=q+(1-q)*y
    a=1-x
    z=l*a/d
    return a*xp(iv(1))-(xi(iv(1))-xi(x))-(z-(1+z).log())/l**2 + c*(x-q)**3*a**2


def verify(q, c, pieces):
    if not cover(pieces,F(0),F(1)):
        return False,'incomplete parameter interval'
    b=bernstein(q,c)
    left,right=half(b)
    assert left[-1].positive() or left[-1].negative()
    assert b[-1].positive() or b[-1].negative()
    if not b[1].negative():
        # For the altered input obtain a bound on the function itself.
        witness=actual_residual(q,c,iv(F(1,8)))
        assert witness.positive()
        return False,{'witness_y':'1/8','residual':decimal_bounds(witness,20)}
    expected={(F(0),F(1,2)):left,(F(1,2),F(1)):right}
    bounds=[root_bound(expected[cell]) for cell in pieces]
    return sum(bounds)<=2,{'roots_per_half':bounds,
                          'bernstein_signs':['0']+['+' if t.positive() else '-' for t in b[1:]]}


def run():
    start=perf_counter()
    a,b=signed_bisect(contact,'0.37','0.39',122)
    q=interval(a,b)
    assert (q-iv('.37990950262637988')).positive()
    assert (iv('.37990950262637989')-q).positive()
    h,d,l=linear_data(q)
    assert d.positive() and (l-18*q**3/(curv(q)*curv(q).sqrt())).positive()
    assert (iv('1.4')-9*q**4).positive()
    cells=[(F(0),F(1,2)),(F(1,2),F(1))]
    yes,data=verify(q,iv('.4'),cells)
    assert yes and sum(data['roots_per_half'])==2
    bad,alter=verify(q,iv('.65'),cells)
    assert not bad and isinstance(alter,dict) and 'witness_y' in alter
    missing,msg=verify(q,iv('.4'),cells[:1])
    assert not missing and 'incomplete' in msg
    return {'seconds':perf_counter()-start,'q':decimal_bounds(q,34),
            'normal':data,'changed_coefficient':alter,'omitted_half':msg}


if __name__=='__main__':
    assert __debug__
    print(run())
