"""All-width barrier for exact joint post-jet scalar tests at the projected directions."""
from fractions import Fraction as F
from flint import arb as A
from upper_cert import ab,b,g,saddle,alpha_q
beta=ab(7)/9
from functools import lru_cache

cap_lower=ab('1.9586659989')

def verify(E,factor,mutant,small,threshold):
    E=ab(E); kappa=ab(factor);a=saddle(E);alpha,q0=alpha_q(a);R=E+g*(a-4)
    def v(m): return (1-m)**2*(1+2*m+3*m**2+4*m**3+5*m**4) # 1-6m^5+5m^6
    assert (v(alpha)-(1-6*alpha**5+5*alpha**6)).contains(0)
    @lru_cache(None)
    def get(point):
        t=ab(point)
        if point==0: return R*alpha**3,R*alpha**3,ab(0)
        if point==2: return E-g*a,ab(0),cap_lower*b.sqrt()
        c=(4-t*t).sqrt()
        th=(t/2).asin()
        p=(q0*(q0+4*beta)).sqrt()
        u=(t/c*((q0+4*beta)/q0).sqrt()).atan()/p
        mass=alpha+((4+q0/beta)*u-th/beta)/A.pi()
        shift=((2*th+(2*th).sin())/A.pi()-q0*(mass-alpha))/beta
        rank=(2*th-(4*th).sin()/2)/A.pi()
        assert mass>alpha and mass<1 and shift>0 and rank>0
        return R*mass**3+2*g*shift*mass**2, R*alpha**6*v(mass)/(mass**3*v(alpha)), cap_lower*(b*rank).sqrt()
    cells=0;todo=[(F(0),F(2))];largest=None
    while todo:
        lo,hi=todo.pop()
        tau=get(lo)[2];mu,h,_=get(hi)
        up=(mu-kappa*h-tau).upper()
        if up<0:
            cells+=1;largest=up if largest is None else largest.max(up);continue
        assert hi-lo>F(1,2**42),(lo,hi,up)
        mid=(lo+hi)/2;todo.extend(((lo,mid),(mid,hi)))
    bad=F(small)
    mu,h,tau=get(bad)
    # Decreasing the proposed shift gives a true positive constraint violation.
    fail=mu-ab(mutant)*h-tau*ab('1.958666')/cap_lower
    assert fail>0
    cost=kappa*kappa*R**2*alpha**6/(2*b*v(alpha))
    assert cost<ab(threshold)
    print('E',E.str(4),'factor',factor,'width cover cells',cells,'worst slack upper',largest.str(13),'shift cost',cost.str(23))
    print('Failed smaller shift',mutant,'at ell=',bad*bad,'positive excess',fail.str(13))
    return cost
if __name__=='__main__':
    cost=verify('1.60','1.00166','1.0013','.000093','3.015782e-8')
    from thin import trial
    from pathlib import Path
    import csv
    rows=csv.DictReader(Path(__file__).with_name('physical.csv').read_text().splitlines())
    value=next(r['stationary_action_numeric'] for r in rows if r['E']=='1.60' and r['steps']=='4')
    gap=trial(ab('1.60'))[0]-cost-(ab(value)+A(0,'1e-20'))
    assert gap>ab('2.69e-11') and gap<ab('2.71e-11')
    print('Exact-scalar floor minus certified four-step action at 1.60:',gap.str(12))
    verify('1.63','1.00975','1.008','.00095','9.645e-7')
    verify('1.66','1.0281','1.022','.00390','8.619e-6')
