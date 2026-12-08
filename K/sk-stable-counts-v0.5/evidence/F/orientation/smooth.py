"""Enclose a finite rounding of the edge atom, preserving the first two moments."""
from pathlib import Path
import csv
from flint import arb as A, acb as C, ctx
from check import parameters, cdf, depths

ctx.prec=150
here=Path(__file__).resolve().parent
eps=A('1e-22')

def integrate(fn):
    value=C.integral(fn,0,1,abs_tol=1e-32,rel_tol=1e-32)
    assert value.imag.contains(0)
    return value.real

def record(e):
    m,d,_,a,t,v,p,c2=parameters(A(e))
    r=m-v/d
    assert 0<r<1
    h0=(1-r)**2
    flat=d/(eps*(h0+r*eps))
    def base(z,analytic):
        return (4-eps*z*z).sqrt(analytic=analytic)/A.pi()
    mass=[eps**(j+1)*eps.sqrt()*integrate(lambda z,flag: z**(2*j+2)*base(z,flag)) for j in range(4)]
    natural=[d*eps**j*eps.sqrt()*integrate(lambda z,flag:z**(2*j)*base(z,flag)/(h0+r*eps*z*z)) for j in range(3)]
    target=[natural[0]+p,natural[1],natural[2]]
    height=(target[0]-flat*mass[0])/(mass[0]-mass[1]/eps)
    assert height>0
    smoothed=[flat*mass[j]+height*(mass[j]-mass[j+1]/eps) for j in range(3)]
    c1=smoothed[1]-target[1]
    c2_poly=4*c1+target[2]-smoothed[2]
    assert (smoothed[0]-target[0]).contains(0)
    assert abs(c1)<eps and abs(c2_poly)<4*eps
    gmin=d/(4*(1+r)**2)
    relative=14*eps/gmin
    loss=-(-relative).log1p()/2+eps*eps.sqrt()/(2*A.pi())*(A(4)/9+A(2)/3*(r*eps/h0).log1p())
    assert 0<loss<A('3e-20')
    pband=target[0]+c1*(2*mass[0]-mass[1])+c2_poly*(3*mass[0]-4*mass[1]+mass[2])
    bandmean=(d-eps).union(d)
    assert 0<pband<1
    def cosine(pb,h):
        slope=pb.sqrt()*h/v
        mean=pb.sqrt()+slope*(t/a.sqrt()-m)
        residual=1-pb*(1+h*h/v)
        assert residual>0
        yvar=residual+slope*slope/a
        return ((C(0,2*mean)-2*yvar).exp()*cdf(C(t,2*slope/a.sqrt()))).real/cdf(t)
    ideal=(-A(2)).exp()-cosine(p,d)
    discrepancy=(-A(2)).exp()-cosine(pband,bandmean)
    assert ideal>0 and discrepancy>ideal*3/4
    beta=2*eps*eps.sqrt()/(3*A.pi())
    kappa=(3*ideal/8)**2/2-beta*(1+32/ideal).log()
    assert kappa>0
    print(e,'edge mass',pband,'corrections',c1,c2_poly,'annealed loss ≤',loss,'second-moment excess ≥',kappa)
    return [str(e),pband.str(16),loss.str(18),kappa.str(18)]
data=[record(e) for e in depths]
assert len(data)==5
def bound_reaches(value,claim):
    result=A(value)-A(claim)
    assert not result.contains(0)
    return result>0
assert bound_reaches(data[-1][3],'.000009') and not bound_reaches(data[-1][3],'.000010')
print('same .72 orientation bound exceeds .000009 and falls below .000010')
with (here/'smooth-costs.csv').open('w',newline='') as out:
    writer=csv.writer(out);writer.writerow(['e','smoothed_band_mass','single_loss_upper_estimator','pair_excess_lower_estimator']);writer.writerows(data)
