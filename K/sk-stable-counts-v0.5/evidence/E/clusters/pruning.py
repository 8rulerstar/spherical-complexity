"""Certify the loss from a second stable state close to a tagged state."""
from one import P,I,D,PTH,one,entropy,rad,radius_slack,_density,_normal_cdf
import csv
def uniform(e,delta,imax):
    m,v,M,lam,g,J=one(e,'0','0');e=P(e);d=P(delta);a=1-2*g
    logK=-lam.square()/(4*g)
    def Iat(z):
        return (-z.square()/2+(z+lam).square()/(2*a)).exp()*_normal_cdf((z+lam)/a.sqrt())/a.sqrt()
    f=-e.square()/2+Iat(e).ln()
    assert (logK-f).upper<D('1.2')
    alpha=P('.98')
    # Every n>=100 and 0<delta<=.0002.
    assert d.upper<D('.0002') and (lam+g*6*d.sqrt()).lower>0
    assert (alpha-d).lower>D('.97')
    umax=(P('.85')+3*d.sqrt())/(P('.97').sqrt())
    udensity=_density(umax)
    shifted_zmin=e-P('.1');step=P('.005')
    ihi=max((Iat(I((shifted_zmin+step*j).lower,(shifted_zmin+step*(j+1)).upper))/alpha.sqrt()).upper for j in range(40))
    cmass=2*(_density(P('0'))-_density(P('3')))
    assert cmass.lower>D('.78') and ihi<D(imax)
    coeff=udensity*cmass/P(imax)
    assert (coeff*d.sqrt()).upper<D('.00249')
    gap=(1-d)*coeff-d.sqrt()*(-d.ln()+P('2.2'))
    return J,gap,coeff,ihi
def main():
    with (PTH/'pruning.csv').open('w') as out:
        w=csv.writer(out);w.writerow(('e','J_lo','J_hi','delta','loss_coefficient_lo','gap_per_sqrt_delta_lo','gap_per_sqrt_delta_hi','I_alpha_upper'))
        for e,delta,imax in [('.72','.00004','2.44'),('.74','.000022','3.27'),('.75','.000014','3.85')]:
            J,g,c,iu=uniform(e,delta,imax)
            assert g.lower>D('.0001')
            # A real integral bound is reevaluated at the enlarged radius.
            _,bad,_,_=uniform(e,'.00015',imax)
            assert bad.upper<0
            w.writerow((e,J.lower,J.upper,delta,c.lower,g.lower,g.upper,iu))
            print(e,'anchored pair deficit >=',g.lower,'sqrt(k/n), radius',delta,'enlarged-radius control at .00015 FAIL',bad.upper)
    for b in ('.01','.093','.00999','.09299'):
        lo,hi=rad(b);good=lo.quantize(D('.000000000001'),rounding='ROUND_FLOOR')
        bad=good+D('.000000000002')
        assert radius_slack(b,good).lower>0>radius_slack(b,bad).upper
        print('uniform isolation b',b,'root',lo,hi,'certified',good,'shifted radius',bad,'FAIL')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()
