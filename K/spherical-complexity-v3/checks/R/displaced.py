"""Directed constants for a displaced near-edge atom, all scalar cuts and gradient windows."""
import csv
from pathlib import Path
import sys
from flint import arb as A,ctx

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'Q'))
from upper_cert import saddle,alpha_q,g,b
from thin import trial
ctx.prec=240

def cert():
    E=A('1.60'); d=A('2e-11'); a=saddle(E); alpha,q=alpha_q(a)
    p=6; d0=p*b; a1=a-alpha*d
    R=E+g*(a-4); kap=A('1.00166')
    D=lambda m:(1-m)**2*(1+2*m+3*m*m+4*m**3+5*m**4)
    # Determinant mark remains in the bulk in both profiles.
    B=A('10.4')
    h=6*E-4*g*a; h1=6*E-4*g*a1
    assert 0<h<h1<2*B.sqrt()
    dv=alpha*(2*a-4)*d+alpha*(1-alpha)*d*d
    diff=(h1*h1-h*h)/(4*B)-((E-g*a1)**2-(E-g*a)**2)/(2*b)-A('.7')*dv/(6*b)
    U,C0,_=trial(E)
    cost=C0*(1+(1+2*g/R*7/6*A('.01')**2)*(kap-1))
    A4=A(next(r['stationary_action_numeric'] for r in csv.DictReader((root.parent/'Q/physical.csv').open()) if r['steps']=='4' and r['E']=='1.60'))+A(0,'1e-20')
    relative=U+diff-cost-A4
    assert diff<0 and diff>-A('7.18231e-13') and relative>A('7.61e-11')

    slope=2/(A.pi()*q)
    mhi=alpha+slope*d.sqrt()
    splus=mhi**6*D(alpha)/(alpha**6*D(mhi))
    assert splus*(1+2*g*d/R)<kap
    assert slope < 1
    cap_pref=A('1.9586659989')*(b/(3*A.pi())).sqrt()
    assert g*(alpha+4)*d*slope**3*d**(A(3)/4)<cap_pref
    assert g*alpha*d < A('1e-11') and g*alpha*d<cap_pref*d**(A(3)/4)
    t=A('.0001')
    inc=t*(4-t*t).sqrt()/(A.pi()*(q+A(7)/9*t*t))
    assert ((alpha+inc)/alpha)**6>kap
    grad_c=6*R+4*g+30*R*alpha**5*(1-alpha)/D(alpha)
    nearest_depth=alpha**5*(grad_c-4*g)**2/(256*d0*q)
    assert t*t < nearest_depth
    # Certified old upper-cover clearance is refreshed by replay.py.
    assert g*alpha*d < A('1.08e-11')
    corr=2*C0*5*d0/R * 7/(6*alpha)*kap
    assert corr<A('.001')
    assert 6*(abs(E+g*a1)+4*g)+corr<31
    # Pure five-spin first-moment upper on the maximum, for gradient sup comparison.
    e=A('2.1'); t5=2/(5*e+(25*e**2-80).sqrt())
    complexity5=(1-A(5).log())/2+10*t5**2-t5.log()-e**2/2
    assert complexity5<0 and A(5).sqrt()>e
    for eta_str in ['1e-11','1e-30']:
        eta=A(eta_str); n=slope*eta.sqrt()
        assert eta<d and 31*n**(A(5)/2) < (A(5).sqrt()-e)*(d0*eta**(A(3)/2)/(3*A.pi())).sqrt()
        if eta_str=='1e-30':
            assert (31**2+d0)*n**5<A('1e-18')
        print('gradient probe',eta_str,'sup mean norm bound',(31*n**(A(5)/2)).str(12))
    # Recompute the uniform old cap clearance for all widths, independently
    # of any wording or rounded number in the Q report.
    from fractions import Fraction
    from functools import lru_cache
    beta=A(7)/9
    @lru_cache(None)
    def old(tq):
        if tq==0: return R*alpha**3,R*alpha**3,A(0)
        if tq==2: return E-g*a,A(0),A('1.9586659989')*b.sqrt()
        t=A(tq.numerator)/tq.denominator
        ang=(t/2).asin(); c=(4-t*t).sqrt()
        v=(t/c*((q+4*beta)/q).sqrt()).atan()/(q*(q+4*beta)).sqrt()
        m=alpha+((4+q/beta)*v-ang/beta)/A.pi()
        j=((2*ang+(2*ang).sin())/A.pi()-q*(m-alpha))/beta
        n=(2*ang-(4*ang).sin()/2)/A.pi()
        return R*m**3+2*g*j*m*m,R*alpha**6*D(m)/(m**3*D(alpha)),A('1.9586659989')*(b*n).sqrt()
    todo=[(Fraction(0),Fraction(2))]; covered=0
    while todo:
        lo,hi=todo.pop()
        if old(hi)[0]-kap*old(hi)[1]+A('1.08e-11')<old(lo)[2]:
            covered+=1
        else:
            assert hi-lo>Fraction(1,2**43)
            mid=(lo+hi)/2
            todo.extend([(lo,mid),(mid,hi)])
    assert covered>=190
    print('Uniform tail scalar slack exceeds 1.08e-11 on',covered,'rational subintervals')
    other=A('3e-9')
    def vdiff(d2):
        a2=a-alpha*d2
        return ((6*E-4*g*a2)**2-h*h)/(4*B)-((E-g*a2)**2-(E-g*a)**2)/(2*b)-A('.7')*(alpha*(2*a-4)*d2+alpha*(1-alpha)*d2*d2)/(6*b)
    # Too far an atom displacement loses more than the available rate margin.
    failed=U+vdiff(other)-cost-A4
    assert failed < 0
    print('Mark shift J-U',diff.str(17),'floor above A4',relative.str(14),'C0 normalized drift error bound',corr.str(12),'pure-5 theta(2.1)',complexity5.str(12),'failed depth 3e-9:',failed.str(10))
if __name__=='__main__':cert()
