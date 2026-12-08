"""Exact monomial-coefficient and sign-cancelling pair controls, independent of P code."""
from fractions import Fraction as F
from math import factorial, prod

dimension = 5
degree = 6
sextic = F(3, 10)
axes = [tuple(F(i == j) for i in range(dimension)) for j in range(dimension)]


def compositions(total, length):
    if length == 1:
        yield (total,)
        return
    for k in range(total + 1):
        for tail in compositions(total - k, length - 1):
            yield (k,) + tail


def partial(u, index, coord):
    if not index[coord]:
        return F(0)
    return index[coord] * prod(a**(power - int(j == coord))
                                for j, (a, power) in enumerate(zip(u, index)))


def exact_block(u, v):
    block = [[F(0) for _ in axes] for _ in axes]
    for idx in compositions(degree, dimension):
        if not sum(idx[2:]):
            continue
        weight = sextic * (factorial(degree) // prod(factorial(k) for k in idx))
        left = [partial(u, idx, j) for j in range(dimension)]
        right = [partial(v, idx, j) for j in range(dimension)]
        for i in range(dimension):
            for j in range(dimension):
                block[i][j] += weight * left[i] * right[j]
    return block


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def closed(u, v):
    q = dot(u, v)
    x = dot(u[:2], v[:2])
    return [[degree * sextic * ((q**5 - (i < 2)*x**5)*(i == j)
              + 5*v[i]*u[j]*(q**4 - (i < 2 and j < 2)*x**4))
              for j in range(dimension)] for i in range(dimension)]


def check():
    r, s = F(20, 101), F(99, 101)
    u = (r, 0, s, 0, 0)
    shared = (r, 0, 0, s, 0)
    cancel = (r*s, 0, -r*r, s, 0)
    mixed = tuple((3*a+4*b)/F(5) for a,b in zip(cancel,u))
    for pair in [(u, shared),(u, cancel),(u, mixed),(u, u),(cancel,cancel)]:
        v, w = pair
        assert dot(v,v)==dot(w,w)==1
        assert exact_block(v,w)==closed(v,w)
    cp = exact_block(u, shared)[4][4]
    cn = exact_block(u, cancel)[1][1]
    assert dot(u,shared)==dot(u[:2],shared[:2])
    assert cp==degree*sextic*r**10 and cp>0
    assert dot(u,cancel)==0
    assert cn==-degree*sextic*(r*r*s)**5 and cn<0
    def cross_abs_at_most(coefficient, limit):
        return abs(coefficient)<=limit
    assert not cross_abs_at_most(cp, F(0))
    assert not cross_abs_at_most(cn, F(0))
    print('Exact 5 x 25 residual mixed-derivative entries agree by monomial enumeration.')
    print('Positive common-transverse entry at exterior overlap 0:',cp)
    print('Negative common-transverse entry at total overlap 0:',cn)
    w,h = F(26,5),F(41,10)
    exp1 = 8-3*w/2
    exp2 = 5-h/4-3*w/4
    exp3 = 2*(3+3*h/4)+3-h/4-3*w/4
    assert (exp1, exp2, exp3)==(F(1,5),F(3,40),F(409,40))
    print('Normalized powers for edge-only, edge-bulk, and frozen-drift terms:',exp1,exp2,exp3)

if __name__=='__main__':
    check()
