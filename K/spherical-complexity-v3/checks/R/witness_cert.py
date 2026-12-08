"""Two gradient variance tilts; directed quadrature and uniform-in-cuts CM bounds."""
from pathlib import Path
import csv,sys
from flint import arb as A, acb, ctx

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'Q'))
from upper_cert import ab,b,g,saddle,alpha_q
from thin import trial
ctx.prec=200
p=6
D0=p*b
E=ab('1.60')
a=saddle(E)
alpha,q0=alpha_q(a)
R=E+g*(a-4)
beta=ab(7)/9
kappa=ab('1.00166')
Cbase=p*R+4*g
Czero=R**2*alpha**6/(2*b*(1-6*alpha**5+5*alpha**6))
dC=2*Czero*p*5*b/R*((1/alpha-1)+(kappa-1)*(ab(7)/6/alpha))
eta=ab('1e-30')
probe_increment=2*eta.sqrt()/(A.pi()*q0)
probe_mass=alpha.union(alpha+probe_increment)
Cband=(Cbase-dC).union(Cbase+dC+10*g*eta)
maxslope=1+2*g/R*(ab(7)/6)*ab('.01')**2
Csc=Czero*(1+maxslope*(kappa-1))

def integrate(fun,lo,hi):
    v=acb.integral(fun,ab(lo),ab(hi),abs_tol=ab('1e-40'),rel_tol=ab('1e-40'))
    assert v.imag.contains(0) and v.real.rad()<ab('1e-32')
    return v.real

def verify():
    assert probe_increment<ab('1e-15')
    assert dC<ab('.000043') and Cband>ab('2.99827') and Cband<ab('2.99837')
    assert Csc<ab('3.010791e-8')
    U,_,_=trial(E)
    s=csv.DictReader((root.parent/'Q/physical.csv').read_text().splitlines())
    action=ab(next(i for i in s if i['E']=='1.60' and i['steps']=='4')['stationary_action_numeric'])+A(0,'1e-20')
    total=ab(0)
    print('scalar baseline C', Cbase.str(18),'max scalar correction',dC.str(18))
    for low,high in [('-1.8','-1.5'),('-.3','0')]:
        def rho(x,an):
            return (4-x*x).sqrt(analytic=an)/(2*A.pi())
        def weight(x,an):
            return rho(x,an)/((2-x)*(q0+beta*(2-x)))
        P=integrate(rho,low,high)
        # Integrate constants separately, so the input C interval does not impair precision.
        W=integrate(weight,low,high)
        W1=integrate(lambda x,an:x*weight(x,an),low,high)
        W2=integrate(lambda x,an:x*x*weight(x,an),low,high)
        norm=Cband**2*W-4*g*Cband*W1+4*g*g*W2
        delta=probe_mass**5*(norm-D0*P)
        lam=D0*(1-probe_mass**5)
        eps=delta/(lam*P)
        assert eps>0 and eps<ab('0.000002')
        assert delta>ab('0.00000003')  # stronger unmodified-witness typicality fails
        # Avoid cancellation on the interval: x^2/2<=-x-log(1-x)<=x^2/[2(1-x)].
        lower=P*eps.lower()**2/4;upper=P*eps.upper()**2/(4*(1-eps.upper()))
        total+=upper
        print('I',low,high,'rank fraction',P.str(16),'uncorrected norm excess',delta.str(9),
              'variance decrease',eps.str(9),'cost bracket',lower.lower().str(9),upper.upper().str(9))
    assert total < ab('1.1e-13')
    gap=U-Csc-total-action
    assert gap>ab('7.67e-11')
    assert gap<ab('7.70e-11')
    thin_gap=U-Czero-total-action
    assert thin_gap>ab('1.2679e-10')
    y1,y2=ab('1e-7'),ab('5e-7')
    t=ab('.0003')
    inc=t*(4-t*t).sqrt()/(A.pi()*(q0+beta*t*t))
    assert ((alpha+inc)/alpha)**6>kappa and t*t<y1
    Cmin=Cband.lower()
    ratio=alpha**5*(Cmin-4*g)**2/(D0*y2*(q0+beta*y2))
    prob=(4-y2).sqrt()*(y2*y2.sqrt()-y1*y1.sqrt())/(3*A.pi())
    rate=prob*(ratio.sqrt()-1)**2/2
    assert Cmin>4*g and ratio>ab('9') and rate>ab('1.4e-10')
    print('upper-probe mass increment <=',probe_increment.str(13),'thin floor above A4',thin_gap.str(15),'next shell mean/typical norm squared >=',ratio.str(12),
          'extra norm gate negative log probability per spin under trial >=',rate.str(12))
    print('extra KL upper',total.upper().str(14),'total KL upper',(Csc+total).upper().str(19),
          'floor above certified A4',gap.str(13),'strengthened unmodified-gradient check rejected.')

if __name__=='__main__':verify()
