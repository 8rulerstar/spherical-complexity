"""Outward bounds for the clipped Brownian shift for two-sided projected tests."""
import csv
from fractions import Fraction as F
from pathlib import Path
from flint import arb as A
from upper_cert import ab,b,g,saddle,alpha_q
from thin import trial

def verify():
    ss=list(csv.DictReader(Path(__file__).with_name('physical.csv').open()))
    for energy,kappa,target,floor in [
        ('1.60','1.00166','3.010791e-8','7.69e-11'),
        ('1.63','1.00975','9.551016e-7','1.60e-8'),
        ('1.66','1.0281','8.382461e-6','4.70e-7')]:
        E=ab(energy);kap=ab(kappa)
        a=saddle(E);alpha,q0=alpha_q(a);R=E+g*(a-4);beta=ab(7)/9
        def D(m):return (1-m)**2*(1+2*m+3*m**2+4*m**3+5*m**4)
        def bounds(t):
            inc=t*(4-t*t).sqrt()/(A.pi()*(q0+beta*t*t))
            return inc,2*t/(A.pi()*q0)
        t=ab('.01');inc,_=bounds(t)
        assert ((alpha+inc)/alpha)**6>kap
        B1=1+2*g/R*ab(7)/6*t*t
        assert B1<ab('1.002')
        c0=R**2*alpha**6/(2*b*D(alpha))
        cost=c0*(1+B1*(kap-1))
        assert cost<ab(target) and cost<kap*kap*c0
        U,old,unused=trial(E)
        assert abs(c0-old)<ab('1e-31')
        a4=A(next(row['stationary_action_numeric'] for row in ss if row['E']==energy and row['steps']=='4'))+A(0,'1e-20')
        diff=U-cost-a4
        assert diff>ab(floor)
        # Positive small width, using rigorous upper cap, not its lower bracket.
        t=ab('.000001');_,up=bounds(t)
        mhi=alpha+up
        mu_hi=R*mhi**3+2*g*t*t*up*mhi**2
        h_lo=R*alpha**6*D(mhi)/(mhi**3*D(alpha))
        cap_hi=ab('1.958666')*(2*b/(3*A.pi())).sqrt()*t*t.sqrt()
        bad=kap*h_lo-mu_hi-cap_hi
        assert bad>ab('1e-8')
        print(energy,'slope bound',B1.str(12),'cost bound',cost.str(18),
              'floor minus stationary four-step',diff.str(12),'old shift lower-cap violation at width 1e-12',bad.str(12))
    # If the affine discrepancy vanished identically the target quadratic would have
    # a double root. Its discriminant is positive. Verify 4g^2 = pb beta exactly.
    assert F(4)*F(7,20)==F(6)*F(3,10)*F(7,9)
    for k in [F(2,5),F(3,8)]:
        # discriminant of (2-x)(1+k^2-kx)
        bb=-(1+k)**2;aa=k;cc=2*(1+k*k)
        assert bb*bb-4*aa*cc==(1-k)**4>0
    print('Bulk jet control: two distinct simple roots; zero discriminant required by a squared affine function fails.')
if __name__=='__main__':verify()
