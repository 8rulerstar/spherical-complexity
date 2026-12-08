"""Directed scalar maximization for the all-index and maximum counts. Output in O/."""
import argparse
import csv
from decimal import Decimal
from io import StringIO
from pathlib import Path
from flint import arb, ctx

ctx.prec = 224
ROOT = Path(__file__).resolve().parent
PREF = '1.6871511348340229248889646320201'
p = 6
b, c = arb(3)/10, arb(7)/10
g = (c/2).sqrt()
h = 4*g
A, B = 2*c+6*b, 2*c+30*b
s, edge = 6*b/A, B.sqrt()
ac = 2-s
curvature = 1/(2*b)-h*h/(2*B)
slope = g/b-h*p/(2*B)
et = ac*curvature/slope
header = ['tag','E','Sigma_all','U_all','a_U','v_U','edge_atom_U',
          'radial_over_sqrtB_U','edge_mark_factor','Sigma_max','U_max']


def omega(x):
    if x<0:
        v, t = omega(-x)
        return v, -t
    if x<2:
        return x*x/4-arb(1)/2, x/2
    if x>2:
        u = 2/(x+(x*x-4).sqrt())
        return u*u/2-u.log(), u
    # |Omega'(x)| <= 1 and the score is Holder of order 1/2 at the edge.
    radius = (x-2).abs_upper()
    assert radius<arb('.01')
    return arb(1)/2+arb(0,radius), arb(1)+arb(0,(2*radius).sqrt()+radius)


def penalty(a):
    z = (a-ac)/s
    assert z<1
    if z<=0:
        return arb(0),arb(0)
    if z>0:
        return (-(-z).log1p()-z-z*z/2)/2, z*z/(2*s*(1-z))
    bound=z.abs_upper()
    assert bound<arb('.01')
    return arb(0,bound**3),arb(0,bound**2/s)


def objective(E,a,gate=False):
    x = (p*E-h*a)/edge
    potential, derivative=omega(x)
    val=(1+(B/A).log())/2+potential-a*a/4-(E-g*a)**2/(2*b)
    grad=g*(E-g*a)/b-a/2-h*derivative/edge
    if gate:
        cost,der=penalty(a)
        val-=cost
        grad-=der
    return val,grad


def stationary(E,gate):
    lo,hi=arb(1),arb('1.87')
    assert objective(E,lo,gate)[1]>0 and objective(E,hi,gate)[1]<0
    for _ in range(103):
        mid=(lo+hi)/2
        der=objective(E,mid,gate)[1]
        if der>0:
            lo=mid
        elif der<0:
            hi=mid
        else:
            # Entire subgradient has derivative at most minus curvature.
            return mid+arb(0,der.abs_upper()/curvature)
    return lo.union(hi)


def fields(E):
    ua=stationary(E,True)
    aa=stationary(E,False)
    sig=objective(E,aa)[0]
    val=objective(E,ua,True)[0]
    face=(p*E-2*edge)/h
    su=objective(E,aa.min(face))[0]
    um=objective(E,ua.min(face),True)[0]
    d=(2-ua)/s
    atom=(1-d)/(1-(1-s)*d)
    return [sig,val,ua,s*(2*d-d*d),atom,(p*E-h*ua)/edge,E+g*ua-4*g,su,um]


def digits(x):
    dec=Decimal(x.mid().str(34,radius=False))
    return format(dec,'.20f')


def cert_summary():
    pt=arb('1.68715113483402292').union(arb('1.68715113483402293'))
    result=fields(pt)
    assert result[0]>arb('.00175156775922') and result[0]<arb('.00175156775924')
    assert result[1]>arb('.00010783823156') and result[1]<arb('.00010783823158')
    fixed=objective(pt,arb(31)/20,True)[0]
    assert fixed>arb('.00010592527958') and fixed<arb('.00010592527960')
    # Rejecting a stronger lower bound at the maximizing a, not just at the trial.
    assert result[1]<arb('.000108')
    print('P bracket inherited from K; Sigma(P)',result[0].str(24),'U(P)',result[1].str(24))
    print('Trial a=31/20',fixed.str(24),'and optimizer excludes the stronger U(P)>=0.000108.')
    val=fields(arb('1.63'))
    assert val[4]>arb('.17170') and val[4]<arb('.17171')
    assert val[6]>arb('.14875') and val[6]<arb('.14877')
    assert val[3]>arb('.5563') and val[3]<arb('.5565')
    assert val[7].overlaps(val[8]) and val[1]>val[8]
    print('At E=1.63: Sigma_all, U_all, a_U, v_U, atom, radial/sqrtB, mark, Sigma_max, U_max')
    print(', '.join(x.str(23,radius=False) for x in val))
    print('Et',et.str(28),'ground-side mark lower at Et', (et+g*ac-4*g).str(24))


def grid():
    energies=[('Et',et)]
    for j in range(15580,16872):
        energies.append(('grid',arb(j)/10000))
    energies.append(('P',arb(PREF)))
    output=StringIO()
    writer=csv.writer(output,lineterminator='\n')
    writer.writerow(header)
    for tag,E in energies:
        result=fields(E)
        assert all(x.rad()<arb('1e-22') for x in result)
        if tag!='Et':
            assert result[0]>result[1] and result[1]>0 and result[4]>0 and result[6]>0
        writer.writerow([tag,digits(E),*map(digits,result)])
    assert len(energies)==1294
    return output.getvalue()


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--check',action='store_true',help='compare against the saved grid')
    args=ap.parse_args()
    cert_summary()
    content=grid()
    destination=ROOT/'spectral-grid.csv'
    if args.check:
        assert destination.read_text()==content
    else:
        destination.write_text(content)
    print('1294 energies; 1292 rational interiors plus Et and P; each tabulated function evaluation radius <1e-22.')
