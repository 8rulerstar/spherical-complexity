"""Typical conditional first-moment floor for arbitrarily many vanishing band widths."""
from fractions import Fraction as F
from flint import arb as R, ctx
from pathlib import Path
import csv

ctx.prec=224
p=6
b,g,s,B=R(3)/10,(R(7)/20).sqrt(),R(9)/16,R(52)/5
A=R(16)/5
def ball(x):
    return R(x.numerator)/x.denominator

def trial(E):
    def score(a):
        y=(a-(2-s))/s
        return -4*g*(p*E-4*g*a)/(2*B)-a/2+g*(E-g*a)/b-y**2/(2*s*(1-y))
    lo,hi=F(145,100),F(155,100)
    assert score(ball(lo))>0 and score(ball(hi))<0
    for _ in range(130):
        mid=(lo+hi)/2
        if score(ball(mid))>0: lo=mid
        else:
            assert score(ball(mid))<0
            hi=mid
    a=ball(lo).union(ball(hi))
    radial=6*E-4*g*a
    assert 0<radial<2*B.sqrt()
    y=(a-(2-s))/s
    K=(-(-y).log1p()-y-y**2/2)/2
    U=(B/A).log()/2+radial**2/(4*B)-a**2/4-(E-g*a)**2/(2*b)-K
    m=1-(2-a)/(1-R(7)/9*(2-a))
    assert 0<m<R('.24')
    rc=E+g*a-4*g
    sig=b*(1-m**6-6*m**5*(1-m))
    assert sig>0
    loss=m**6*rc**2/(2*sig)
    # Independent direct inversion on the value/towards-axis gradient block.
    e=E-g*a
    ell=-2*g*(2-a)*(m/(1-m)).sqrt()
    corr=[m**3, (6*m**5*(1-m)).sqrt()]
    z=[e/b.sqrt(),ell/(6*b).sqrt()]
    from flint import arb_mat
    mat=arb_mat([[int(i==j)-corr[i]*corr[j] for j in range(2)] for i in range(2)])
    v=arb_mat(2,1,z)
    direct=((v.transpose()*mat.solve(v))[0,0]-sum(t*t for t in z))/2
    assert (loss-direct).contains(0) and loss.rad()<R('1e-32') and direct.rad()<R('1e-32')
    return U,loss,U-loss

if __name__=='__main__':
    ref=list(csv.DictReader(Path(__file__).with_name('physical.csv').open()))
    for e in ('1.60','1.63','1.66'):
        U,d,v=trial(R(e))
        action=R(next(row['stationary_action_numeric'] for row in ref if row['E']==e and row['steps']=='4'))
        # physical_cert.py encloses each action inside its CSV value +/- 1e-20.
        action+=R(0,'1e-20')
        gap=v-action
        floor={'1.60':'1.26e-10','1.63':'2.52e-8','1.66':'7.05e-7'}[e]
        assert gap>R(floor)
        assert v>action+R('1e-10') # the proposed 1e-10 close upper fails.
        print(e,'vanishing-band first-moment floor',v.str(25),'decrement',d.str(18),'floor above four-step',gap.str(10))
