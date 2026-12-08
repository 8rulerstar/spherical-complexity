"""High-precision entropy and shift-Hessian replay in natural field coordinates."""
import csv
from pathlib import Path
from mpmath import mp

mp.dps = 62
HERE = Path(__file__).absolute().parent
M = mp.mpf


def gaussian_integrals(k, a):
    # Integration by parts of x^j exp(kx-a x²/2) on the positive half-line.
    Z = mp.sqrt(mp.pi/(2*a))*mp.exp(k*k/(2*a))*mp.erfc(-k/mp.sqrt(2*a))
    mean = (k+1/Z)/a
    second = (1+k*mean)/a
    return Z,mean,second


def direct(e,eps,with_integral=False):
    m = 2*e
    target = 2-m-eps+m*m
    def residual(k,a):
        _,m1,m2 = gaussian_integrals(k,a)
        return m1-m, m2-target
    k,a = mp.findroot(residual,(mp.mpf(2),mp.mpf('1.6')),tol=mp.mpf('1e-56'))
    Z,m1,m2 = gaussian_integrals(k,a)
    assert a>1 and max(abs(x) for x in residual(k,a)) < mp.mpf('1e-51')
    v = m2-m1*m1
    H = mp.log(Z)-k*m1+a*m2/2
    if with_integral:
        def h(x):
            lp=k*x-a*x*x/2-mp.log(Z)
            return -lp*mp.exp(lp)
        Hquad=mp.quad(h,[0,m,mp.inf])
        assert abs(H-Hquad)<mp.mpf('1e-54')
        H=Hquad
    J = mp.log(2)-mp.log(2*mp.pi)/2+H-v/2-e*e

    # Evaluate the three Hessian entries before optimizing two Gaussian shifts.
    ymean=m1-e
    herm2=m2-2*e*m1+e*e-1
    Lr=ymean*ymean
    Lrr=herm2*herm2-Lr*Lr
    Gzr=ymean+ ymean*(v-1)
    Gzz=v-2
    K=-1+2*Lr+Lrr-2*Gzr**2/Gzz
    return J,K


def enclosed(x, row, name):
    assert M(row[name+'_lo'])<=x<=M(row[name+'_hi']),(name,mp.nstr(x,40),row)


def main():
    energies={}
    rows=list(csv.DictReader((HERE/'loss.csv').open()))
    with (HERE/'independent.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['e','epsilon','J_natural','loss_natural','Rqq_via_profile'])
        for row in rows:
            e,ep=map(M,(row['e'],row['epsilon']))
            if e not in energies:
                J0,K0=direct(e,M(0),with_integral=True)
                assert abs(K0)<M('1e-53')
                energies[e]=J0
            J,K=direct(e,ep,with_integral=ep==M('.001'))
            delta=energies[e]-J
            for val, key in ((J,'J_epsilon'),(delta,'loss'),(K,'Rqq')):
                # The exact rational K can coincide with an interval endpoint.
                if key=='Rqq':
                    assert M(row[key+'_lo'])-M('1e-53')<=val<=M(row[key+'_hi'])+M('1e-53')
                else:enclosed(val,row,key)
            w.writerow([row['e'],row['epsilon'],*[mp.nstr(x,48) for x in (J,delta,K)]])
    zero=mp.findroot(lambda e:direct(e,M(0))[0],(M('.754'),M('.759')))
    check=direct(M('.7575'),M(0),True)[0]
    with (HERE/'zero.csv').open() as f:
        a,b=list(csv.DictReader(f))
    assert M(a['lo'])<zero<M(a['hi']) and M(b['lo'])<check<M(b['hi'])
    print('checked',len(rows),'slack cases,',len(energies),'cap degeneracies')
    print('zero',mp.nstr(zero,42),'J at .7575',mp.nstr(check,42))
    print('direct entropy integral replay on every depth at zero slack and at .001')
    print('profile Hessian includes the shift-optimization correction at every depth')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    main()
