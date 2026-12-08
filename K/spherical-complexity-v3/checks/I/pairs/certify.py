"""Outward-rounded all-overlap certificate for the two component-energy marks."""
from flint import arb as R, ctx
from fractions import Fraction
ctx.prec = 160
C, B = R(7)/10, R(3)/10
A = 2*C+6*B
XI2 = 2*C+30*B
G = (C/2).sqrt()
S = 6*B/A
PARAMETERS = (('1.60','1.32'),('1.63','1.40'),('1.66','1.42'))

def rational(x):
    return R(x.numerator)/x.denominator

def logquot(x):
    # On dyadic intervals [lo,hi]>=0, Arb can extend slightly below 0.
    # The decreasing analytic continuation to x>-1 enables directed endpoints.
    def fn(t):
        if t == 0: return R(1)
        return t.log1p()/t
    return fn(x.lower()).union(fn(x.upper()))

def excess_over_square(x, E, a):
    """Analytic extension at x=0 and x=1; x=q^2."""
    y,z = G*a,E-G*a
    h = 2*C+6*B*x*x
    L = 6*B*(1+x)*(A+h)/(A*A)
    P = h + 6*B*(1+x) + 2*C + 30*B*x*x
    d1=C*(1+x);d2=B*(1+x**3)
    k1=2*C;k2=6*B*x*x
    T=P-x*(k1*k1/d1+k2*k2/d2)
    if not T>0:
        raise ValueError("denominator enclosure too wide")
    return -L*logquot(x*L)/2 + y*y/d1 + z*z*x*x/d2 - (y*k1/d1+z*k2/d2)**2/T

def certify(E, a, bound):
    todo = [(Fraction(0),Fraction(1))]
    leaves = []
    while todo:
        lo,hi=todo.pop(); mid=(lo+hi)/2
        x=rational(lo).union(rational(hi))
        try:
            box=excess_over_square(x,E,a)
        except ValueError:
            box=None
        if box is not None and box < bound:
            leaves.append((lo,hi,box.upper()));continue
        val=excess_over_square(rational(mid),E,a)
        if val > bound:
            return False,mid,val
        assert hi-lo > Fraction(1,2**55), (lo,hi,box)
        todo.extend(((lo,mid),(mid,hi)))
    leaves.sort()
    assert leaves[0][0]==0 and leaves[-1][1]==1
    assert all(u[1]==v[0] for u,v in zip(leaves,leaves[1:]))
    return True,len(leaves),max(row[2] for row in leaves)

def one(E,a):
    r=6*E-4*G*a
    x=r/XI2.sqrt()
    if x>2:
        k=2/(x+(x*x-4).sqrt());omega=k*k/2-k.log()
    else:
        assert -2<x<2
        omega=x*x/4-R(1)/2
    J=(1+(XI2/A).log())/2+omega-a*a/4-(E-G*a)**2/(2*B)
    return r-2*XI2.sqrt(),J

if __name__=='__main__':
    for e,a in PARAMETERS:
        E=R(e);mark=R(a);gap,J=one(E,mark)
        assert gap>R('.015') and J>R('.005') and mark+S<2
        ok,n,worst=certify(E,mark,R('-.003'))
        assert ok
        # Identical full-interval routine with a stricter proposed margin.
        ok,witness,failed=certify(E,mark,R('-.10'))
        assert not ok and failed>R('-.10')
        print('E',e,'a',a,'J',J.str(25),'Hessian margin',gap.str(19))
        print('PASS Delta(q)/q^2 < -0.003;',n,'dyadic leaves; worst enclosure upper',worst.str(14))
        print('FAIL Delta(q)/q^2 < -0.10; x=q^2 =',witness,'gives',failed.str(14))
    for e,a,q in [('1.6','1.47351947756','.20'),('1.63','1.496241255214','.30'),('1.66','1.516907604799','.35')]:
        x=R(q)**2;ex=x*excess_over_square(x,R(e),R(a))
        assert ex>R('.0001')
        print('Numerator of unweighted scalar-mark pair envelope exceeds product at E',e,'a',a,'q',q,ex.str(19))
