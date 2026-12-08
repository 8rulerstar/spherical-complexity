"""Directed index fractions giving a critical point at each depth."""
from flint import arb as A, acb as C, ctx
from mpmath import mp

ctx.prec=160
mp.dps=55
def f(z, analytic):
    return (A('1.4')+9*z**4).sqrt(analytic=analytic)
# Integrate on several panels for a positive branch of the complex square root.
L=sum(C.integral(f,A(i)/4,A(i+1)/4,rel_tol=1e-35,abs_tol=1e-36).real for i in range(4))
assert L>A('1.6868914480585') and L<A('1.6868914480586')
check=mp.quad(lambda z:mp.sqrt(mp.mpf('1.4')+9*z**4),[0,.3,.7,1])
assert L.contains(A(mp.nstr(check,45)))
print('L',L.str(35))
def semicircle(t):
    return A('.5')+((t/2).asin()+t*(4-t*t).sqrt()/4)/A.pi()
for s in ('1.60','1.63','1.66'):
    e=A(s); t=2*e/L
    prob=semicircle(t)
    numerical=mp.quad(lambda x:mp.sqrt(4-x*x)/(2*mp.pi),[-2,0,2*mp.mpf(s)/check])
    assert 0<prob<1 and prob.contains(A(mp.nstr(numerical,45)))
    # Re-test the assertion that this index fraction yields the prescribed depth
    # after omitting the 2 from the radial derivative identity.
    wrong_t=e/L
    assert not semicircle(wrong_t).contains(A(mp.nstr(numerical,45)))
    print(s,'semicircle quantile',t.str(25),'index/(N-1)',prob.str(25))
