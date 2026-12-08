"""Explicit positive-width version of the all-direction bulk-gradient exclusion."""
from edge_gradient import A, b, g, d0, beta, saddle, alpha_q, cube_integral, calc

def excess(energy,width,base=None):
    E=A(energy)
    a=saddle(E)
    alpha,q0=alpha_q(a)
    outer=A(width)
    w,_,_,_,_,U,A4 = calc(energy) if base is None else base
    assert outer < w/256 and outer>0
    gain=outer.sqrt()*2/(A.pi()*q0)
    m=alpha.union(alpha+gain)
    d=(1-m)**2*(1+2*m+3*m**2+4*m**3+5*m**4)
    x=(2-outer).union(A(2))
    R=E+g*a-2*g*x
    rho0=2*outer*outer.sqrt()/(3*A.pi())
    Tmax=A('1.958666')*(b*rho0).sqrt()
    W=(-Tmax).union(Tmax)
    bias=m**3*R-W
    C=6*(E+g*a)-10*g*x+30*m**2*(1-m)*bias/d
    assert bias>0 and C>4*g
    delta=bias**2/(2*b*d)
    for j in range(1,16):
        lo=w.sqrt()*j/16
        hi=w.sqrt()*(j+1)/16
        def measure(t, flag):
            return t*t*(4-t*t).sqrt(analytic=flag)/A.pi()
        P=cube_integral(measure,lo,hi)
        # Use a fixed lower endpoint in the quadrature to avoid propagating
        # an interval constant through the analytic-error tolerance.
        c=C.lower()
        def func(t,flag):
            return alpha**5*(c-4*g+2*g*t*t)**2*(4-t*t).sqrt(analytic=flag)/(A.pi()*(q0+beta*t*t))
        norm=cube_integral(func,lo,hi).sqrt()
        H=d0.sqrt()*(P.sqrt()+(5*rho0).sqrt())
        delta+=(norm-H).max(0)**2/(2*d0)
    return delta.lower()-(U-A4)

if __name__=='__main__':
    for e,width,gap in [('1.60','1e-11','8.51e-10'),('1.63','1e-10','4.91e-8'),('1.66','1e-9','3.77e-7')]:
        ans=excess(e,width)
        print(e,'edge width',width,'explicit lower estimator for exclusion vs A4',ans.str(15))
        assert ans>A(gap)
    failed=excess('1.66','1.88e-6')
    assert failed<0
    print('Enlarged cap at 1.66 fails to certify exclusion:',failed.str(12))
