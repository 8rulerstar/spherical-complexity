"""Outward pointwise brackets shared by the exact-law and four-moment families."""
from pathlib import Path
import csv,sys
from statistics import NormalDist
from decimal import Decimal as D
from importlib.util import spec_from_file_location,module_from_spec
import certify as cert
from cap_verify import params,upper
P=cert.D
src=P.parent/'pair-law/certify.py'
spec=spec_from_file_location('mass_certificate',src);w=module_from_spec(spec);spec.loader.exec_module(w)
I=w.I;pt=w.P

def conditional(e):
    t,a,J=w.calculate(e);prob=w._normal_cdf(t);m=2*pt(e);v=2-m
    N=w.N;n=NormalDist();tbar=float((t.lower+t.upper)/2);cuts=[-t]
    for i in range(1,N):
        z=D(str(n.inv_cdf(n.cdf(-tbar)+n.cdf(tbar)*i/N)));err=D('1e-12');seg=I(z-err,z+err)
        target=1-prob+i*prob/N
        assert w._normal_cdf(pt(seg.lower)).upper<target.lower and w._normal_cdf(pt(seg.upper)).lower>target.upper
        cuts.append(seg)
    phi=[w._density(x) for x in cuts]+[pt(0)];prod=[xx*p for xx,p in zip(cuts,phi)]+[pt(0)]
    b=[];b2=[]
    for j in range(N):
        g=(phi[j]-phi[j+1])*N/prob;g2=1+(prod[j]-prod[j+1])*N/prob
        b.append((t+g)/a.sqrt());b2.append((t.square()+2*t*g+g2)/a)
    assert sum(b,pt(0)).lower<N*m.upper and sum(b,pt(0)).upper>N*m.lower
    v2=m.square()+v
    assert sum(b2,pt(0)).lower<N*v2.upper and sum(b2,pt(0)).upper>N*v2.lower
    return b,b2,J,t

def main():
    count=w.load_cells();rows=w.check_marginals(count);allrows=[]
    proposals=list(csv.DictReader((P.parent/'lower/exact/cap-dual.csv').open()))
    certs=list(csv.DictReader((P.parent/'pair/certificate.csv').open()))
    for e in ('0.72','0.74','0.75'):
        b,b2,J,t=conditional(e);m=2*pt(e);v=2-m
        G=w.rate_gap(count,rows,b,b2)+v+m.square()/2-pt('1.625')
        if e=='0.75':
            H=D(next(r['true_excess_upper'] for r in certs if D(r['e'])==D(e) and r['mode']=='hard' and D(r['q'])==D('.83')))
            assert G.lower>D('.00114858') and G.upper<D('.001149') and H<D('.004')
        else:
            row=min((r for r in proposals if r['e']==e),key=lambda r:abs(float(r['q'])-.83))
            prm=params(e,0,row['t']);tr=[cert.A(row[k]) for k in ('plus','minus','lam','gam')]
            H=D(str(upper(cert.A('.83'),prm,tr,False,1)[0].upper().str(16,radius=False)))+D('1e-16')
            assert G.upper<H<0
        print(e,'J',J,'q=.83',G,'<= excess <=',H,flush=True)
        allrows.append((e,0,str(J.lower),str(J.upper),'.83',G.lower,H,'zero supremum, unattained' if H<0 else 'positive excess'))
    # Transport the same integer coupling through two nearby energies.
    # The lower-energy negative sign is only a test of this feasible trial.
    signs=[]
    for energy in ('.748917','.748918'):
        x,x2,J,_=conditional(energy);m=2*pt(energy)
        witness=w.rate_gap(count,rows,x,x2)+(2-m)+m.square()/2-pt('1.625')
        print('[구간산술 인증] fixed coupling',energy,'J',J,'excess',witness,flush=True)
        signs.append(witness)
        if energy=='.748918':
            shift=[w.SHIFT[0]+pt('.01'),w.SHIFT[1]]
            mutated=w.rate_gap(count,rows,x,x2,shift)+(2-m)+m.square()/2-pt('1.625')
            assert mutated.upper<0
            print('FAIL displaced agreement shift at same energy and q',mutated,flush=True)
    assert signs[0].upper < 0 < signs[1].lower
    assert len(allrows)==3
    with (P/'comparison.csv').open('w') as file:
        out=csv.writer(file);out.writerow(('e','b','single_lo','single_hi','q','exact_law_and_four_excess_lo','exact_law_and_four_excess_hi','global_status'));out.writerows(allrows)
if __name__=='__main__':main()
