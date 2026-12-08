"""Exact checks for the latitude covariance, response expansion and gradient cost."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def projected_covariance(r, s, x, y, remove_through=1):
    """Dot products of six-tensor coefficients after orthogonal jet projection."""
    u = (r, s * x[0], s * x[1])
    v = (r, s * y[0], s * y[1])
    out = F(0)
    for indices in product(range(3), repeat=6):
        if sum(i != 0 for i in indices) > remove_through:
            out += prod(u[i] * v[i] for i in indices)
    return F(3, 10) * out


def scalar_covariance(r, s, q, remove_through):
    return F(3, 10) * sum(comb(6, k) * r**(12-2*k) * s**(2*k) * q**k
                           for k in range(remove_through+1, 7))


def algebra(left, right, weights):
    a, u = left
    b, v = right
    uv = sum(w*x*y for w, x, y in zip(weights, u, v))
    au, bv = sum(w*x for w, x in zip(weights,u)), sum(w*y for w,y in zip(weights,v))
    off = [(a-au)*v[i]+(b-bv)*u[i]
           -sum(weights[j]*(u[i]-u[j])*(v[i]-v[j]) for j in range(i))
           for i in range(len(weights))]
    return (a*b-uv, off)


def check_response():
    # Rational nonzero example for arbitrary finite-level shapes.
    w = [F(1,9), F(2,9), F(6,9)]
    shape = [F(1,11), F(3,8), F(7,9)]
    A, d, beta, rd = F(16,5), F(7,5), F(2,3), F(5,11)
    L = ((A-d)*rd-d*beta)/(A+d)
    def linear_score(t, slope):
        off = [t*x for x in shape]
        # The exact polynomial below keeps T=F' C^{-1} through linear order.
        _, out = algebra((rd,[slope*x for x in off]),(A,[(d-A)*x for x in off]),w)
        return [d*beta*q+d*slope*q+z for q,z in zip(off,out)]
    a = linear_score(F(1), L)
    b = linear_score(F(-1), L)
    assert all(x-y == 0 for x,y in zip(a,b))
    a = linear_score(F(1), L+F(1,100))
    b = linear_score(F(-1), L+F(1,100))
    assert all((x-y)/2 == (A+d)*q/100 for x,y,q in zip(a,b,shape))
    return max((x-y)/2 for x,y in zip(a,b))


def check_root_cost():
    # Actual g^2=7/20, choose E/g rational so the full norm stays rational.
    # V=span(e0,e1); its two eigenvalues are deliberately distinct.
    u = (F(9,25), F(12,25), F(4,5))
    spectrum = (2,F(19,10),-1)
    p,b,g2,energy_over_g = 6,F(3,10),F(7,20),F(27,10)
    a = sum(x*x*y for x,y in zip(u,spectrum))
    m = sum(x*x for x in u[:2])
    x_bar = sum(x*x*y for x,y in zip(u[:2],spectrum[:2]))/m
    v_band = sum(x*x*(y-x_bar)**2 for x,y in zip(u[:2],spectrum[:2]))/m
    target = tuple(-2*(y-a)*x for x,y in zip(u,spectrum))
    raw = F(0)
    for index in product((0,1),repeat=p):
        tensor = (energy_over_g-a)*prod(u[j] for j in index)
        tensor += sum(target[index[i]]*prod(u[j] for k,j in enumerate(index) if k!=i)
                      for i in range(p))/p
        raw += tensor*tensor
    raw *= g2/b
    scalar = m**p*g2/b*(energy_over_g+a-2*x_bar)**2
    closed = scalar+m**p*g2/b*4*v_band/p
    assert raw == closed and raw > scalar
    return raw-scalar


def main():
    print('[증명] projected tensor norm exceeds scalar-only formula by',check_root_cost())
    r, s = F(3,5), F(4,5)
    x, y = (1,0), (F(3,5), F(4,5))
    q = F(3,5)
    direct = projected_covariance(r,s,x,y)
    assert direct == scalar_covariance(r,s,q,1)
    assert direct > scalar_covariance(r,s,q,2)  # erasing the quadratic term fails
    # Direct second derivative via polarization of the joint directional derivatives
    # at x=e1, y=e2 on the latitude. Each mixed derivative selects a degree-2 term.
    def tangent_component(indices,u,h):
        return sum(h[indices[i]]*prod(u[j] for k,j in enumerate(indices) if k!=i)
                   for i in range(len(indices)))
    u,v=(r,s,0),(r,0,s)
    du,dv=(0,0,s),(0,s,0)
    mixed=F(3,10)*sum(tangent_component(I,u,du)*tangent_component(I,v,dv)
                         for I in product(range(3),repeat=6) if sum(i!=0 for i in I)>=2)
    predicted=2*F(3,10)*comb(6,2)*r**8*s**4
    assert mixed == predicted > 0
    # Work in units of sqrt(35) for the dimensionful quantities.
    p, b, gs, eta, ac = 6, F(3,10), F(1,10), F(9,16), F(23,16)
    ets = F(2507,9520)
    es = ets-gs*ac
    excess = 35*(p*es-2*gs*eta*(p-1))**2+4*35*gs**2*eta-p*b
    coeff = excess**2/(4*(p*b)**2)
    assert excess == -F(13851,80920)
    assert coeff == F(2368521,1047687424)
    def exceeds(bound):
        return coeff >= bound
    assert exceeds(F(226,100000)) and not exceeds(F(227,100000))
    print('[증명] tensor projection agrees with the binomial kernel at q=3/5.')
    print('[증명] deleting degree two fails by',direct-scalar_covariance(r,s,q,2))
    print('[증명] geodesic plane conditional gradient covariance at q=0:', mixed)
    print('[증명] mutated response slope +1/100 leaves nonzero linear residual',check_response())
    print('[증명] signed norm shift coefficient:',excess,'; norm rate coefficient:',coeff)
    print('[증명] computed coefficient satisfies 0.00226 <= c < 0.00227; strengthened lower fails.')


if __name__=='__main__':
    main()
