"""Costs of the upper-edge scalar and nearby bulk-gradient marks at the spectral maximizing profile."""
import csv
from pathlib import Path
import sys
from flint import arb as A, acb, ctx

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent/'Q'))
from upper_cert import saddle, alpha_q
from thin import trial

ctx.prec = 224
p = 6
b = A(3)/10
g = (A(7)/20).sqrt()
beta = A(7)/9
d0 = p*b

def cube_integral(fn, lo, hi):
    result = acb.integral(fn, lo, hi, abs_tol=A('1e-38'), rel_tol=A('1e-38'))
    assert result.imag.contains(0) and result.real.rad() < A('1e-30')
    return result.real

def calc(energy):
    E = A(energy)
    a = saddle(E)
    alpha, q0 = alpha_q(a)
    D = (1-alpha)**2*(1+2*alpha+3*alpha**2+4*alpha**3+5*alpha**4)
    R = E+g*(a-4)
    C0 = R**2*alpha**6/(2*b*D)
    # Regress the bulk gradient on the root jet and then on X(z)=0.
    C = 6*R+4*g+30*R*alpha**5*(1-alpha)/D
    w = alpha**5*(C-4*g)**2/(d0*q0)
    cuts = [w.sqrt()*A(j)/16 for j in range(1,17)]
    charge = A(0)
    details = []
    for left, right in zip(cuts, cuts[1:]):
        def mass(t, analytic):
            return t**2*(4-t**2).sqrt(analytic=analytic)/A.pi()
        def mean(t, analytic):
            return alpha**5*(C-4*g+2*g*t**2)**2*(4-t**2).sqrt(analytic=analytic)/(A.pi()*(q0+beta*t**2))
        P = cube_integral(mass, left, right)
        L = cube_integral(mean, left, right)
        radius = (d0*P).sqrt()
        gain = L.sqrt()-radius
        assert gain > 0
        charge += gain**2/(2*d0)
        details.append((gain,P,L))
    U, loss, _ = trial(E)
    assert abs(C0-loss)<A('1e-28')
    rows = csv.DictReader((root.parent/'Q/physical.csv').read_text().splitlines())
    A4 = A(next(r['stationary_action_numeric'] for r in rows if r['E']==energy and r['steps']=='4')) + A(0,'1e-20')
    excess = C0+charge-(U-A4)
    return w,C,C0,charge,excess,U,A4

if __name__=='__main__':
    for energy in ('1.60','1.63','1.66'):
        vals=calc(energy)
        low,high={'1.60':('8.5393e-10','8.540e-10'),'1.63':('4.9202e-8','4.921e-8'),'1.66':('3.7950e-7','3.796e-7')}[energy]
        assert vals[4]>A(low) and vals[4]<A(high)
        # The sharper proposed exclusion fails for the SAME certified
        # separating-hyperplane cost, not for the unknown exact probability.
        proposed={'1.60':'9e-10','1.63':'5e-8','1.66':'4e-7'}[energy]
        assert vals[4]<A(proposed)
        print(energy,'width, mark C, scalar loss, extra charge, conditional upper below A4',*[v.str(18) for v in vals[:5]])
