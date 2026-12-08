"""Sign of the local widened-band quadratic-density bound for mixed edge/bulk pairs."""
from flint import arb as A,ctx
from math import asin, sin, log1p
ctx.prec=220

def upper(q,T,c):
    # 2-x<=T^2; semicircle mass via theta=acos(x/2).
    phi=(T/2).asin()
    mass=(2*phi-(4*phi).sin()/2)/A.pi()
    return (mass*(-c*c).log1p()-(1-mass)*(-q**10).log1p())/2, mass

if __name__=='__main__':
    for E,Q,S in [('1.60','.080','.0014'),('1.63','.130','.0061'),('1.66','.160','.0121')]:
        q,T,c=map(A,(Q,S,'.73'))
        bound,mass=upper(q,T,c)
        assert bound<0
        # Remove the shared continuous mass while keeping the same total overlap.
        # The angular-entropic absorption tested here then genuinely fails.
        wrong,_=upper(q,T,A(0))
        assert wrong>0
        # Independently integrate the real semicircle without the difference of primitive values.
        from scipy.integrate import quad
        from math import sqrt,pi
        r=float(S); x=float(Q)
        P=quad(lambda t:t*t*sqrt(4-t*t)/pi,0,r,epsabs=1e-25)[0]
        simple=(P*log1p(-.73**2)-(1-P)*log1p(-x**10))/2
        assert abs(simple-float(bound))<2e-13*abs(simple)
        print(E,'band width',(T*T).str(13),'signed upper',bound.str(18),'zero bulk-cosine control',wrong.str(12))
