"""[구간산술 인증] Comparison of two upper bounds at exactly specified energies."""
import sys
sys.dont_write_bytecode=True
import csv
from decimal import Decimal as D
from pathlib import Path
DIR=Path(__file__).absolute().parent
sys.path.insert(0,str(DIR.parents[2]/'v0.3.0/stable-counts/p-spin-checks/cert/upstream'))
from interval_normal import Interval as I,_normal_cdf,_density
P=I.point
def props(E):
    e=P(E)
    lo,hi=D('.5'),D(3)
    def f(v):
        t=P(v)
        return t+_density(t)/_normal_cdf(t)-2*e
    assert f(lo).upper<0<f(hi).lower
    for i in range(75):
        t=(lo+hi)/2
        v=f(t)
        if v.upper<0:lo=t
        elif v.lower>0:hi=t
        else:raise ArithmeticError(v)
    t=I(lo,hi)
    F=_normal_cdf(t);s=_density(t)/F
    V=1-2*e*s
    lam=e-s
    sigma=(2*F).ln()+s.square()/2-e.square()
    theta=e+(e.square()-1+V).sqrt()
    assert theta.lower>1
    delta=theta+1/theta-2
    return sigma,lam,delta.square()/4
def main():
    rows=[]
    for E,Ep in [('.70','.7012'),('.72','.7247'),('.74','.7512'),('.75','.7658'),('.76','.7814')]:
        a,l,g=props(E);ap,lp,gp=props(Ep)
        old=a-g
        val=ap+2*lp*(P(Ep)-P(E))-gp
        diff=old-val
        assert val.lower>0 and diff.lower>0
        rows.append((E,Ep,old.lower,old.upper,val.lower,val.upper,diff.lower,diff.upper))
        print('[구간산술 인증]',*rows[-1])
        if E=='.72':
            assert diff.lower>D('.0000328') and diff.upper<D('.0000330')
            print('[구간산술 인증] comparison at .72, .7247: PASS improvement > .0000328; FAIL improvement > .0000330')
    with (DIR/'energy-tilts.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e_target','e_tilt','old_lo','old_hi','trial_lo','trial_hi','improvement_lo','improvement_hi'))
        w.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    main()
