"""[구간산술 인증] Exact masses and directed continuous Gaussian-entropy score."""
import sys
sys.dont_write_bytecode=True
from decimal import Decimal as D
from pathlib import Path
from statistics import NormalDist
import math
import csv
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parent/'field'))
from field_rates import calculate
from interval_normal import Interval as I, _normal_cdf, _density
P=I.point
N=128
DEN=200*N*N*10**9
W=[P('.915'),P('.085')]
R=[P('.83'),P('-.83')]
SHIFT=[P('.7901'),P('.3182')]

def load_cells():
    count=[[[0]*N for _ in range(N)] for _ in range(2)]
    links=list(csv.DictReader((HERE/'cells.csv').open()))
    assert len(links)==N*(N+1)//2
    for row in links:
        i,j=int(row['i']),int(row['j'])
        assert 0<=i<=j<N and count[0][i][j]==0
        for s,k in enumerate(('agree','disagree')):
            c=int(row[k]);assert c>0
            count[s][i][j]=count[s][j][i]=c
    return count

def check_marginals(count):
    rows=[[sum(a) for a in c] for c in count]
    assert [sum(s) for s in rows]==[183*DEN//200,17*DEN//200], 'block mass'
    assert all(sum(v)==DEN//N for v in zip(*rows)), 'site marginal'
    assert all(c[i][j]==c[j][i] for c in count for i in range(N) for j in range(i)), 'exchange symmetry'
    return rows

def quantile_moments():
    t,a,single=calculate('.75');den=_normal_cdf(t);norm=NormalDist()
    cuts=[-t]
    t0=float((t.lower+t.upper)/2)
    for j in range(1,N):
        target=1-den+j*den/N
        seed=D(str(norm.inv_cdf(norm.cdf(-t0)+norm.cdf(t0)*j/N)))
        radius=D('1e-12')
        l,h=seed-radius,seed+radius
        assert _normal_cdf(P(l)).upper<target.lower and _normal_cdf(P(h)).lower>target.upper
        cuts.append(I(l,h))
    d=[_density(c) for c in cuts]+[P(0)]
    zphi=[c*f for c,f in zip(cuts,d)]+[P(0)]
    loc=[];second=[]
    for j in range(N):
        g=(d[j]-d[j+1])*N/den
        g2=1+(zphi[j]-zphi[j+1])*N/den
        loc.append((t+g)/a.sqrt())
        second.append((t.square()+2*t*g+g2)/a)
    assert sum(loc,P(0)).lower<=D('1.5')*N<=sum(loc,P(0)).upper
    assert sum(second,P(0)).lower<=D('2.75')*N<=sum(second,P(0)).upper
    return loc,second,single

def rate_gap(count,rows,loc,second,shift=SHIFT):
    h=sum((-w*w.ln() for w in W),P(0))
    value=h-P(2).ln()+P('1.625')
    for w,r,c,rs,z in zip(W,R,count,rows,shift):
        y=[m-z for m in loc]
        diag=sum((v*(v2-2*z*m+z.square()) for v,v2,m in zip(rs,second,loc)),P(0))/DEN
        corr=P(0);entropy=P(0)
        for i in range(N):
            for j in range(i,N):
                mass=P(c[i][j])/DEN
                multiplicity=(1 if i==j else 2)
                corr+=multiplicity*mass*y[i]*y[j]
                entropy+=multiplicity*mass*(mass*(N*N)/w).ln()
        value-=z.square()/2+w*(1-r.square()).ln()/2+(diag-r*corr)/(1-r.square())+entropy
    return value

def run():
    count=load_cells();rows=check_marginals(count)
    print('Exact support and integer constraints accepted:',N,'bins;',DEN,'total mass units')
    # Conserve both block masses and exchange symmetry, but change two marginal bins.
    count[0][0][0]-=1;count[0][1][1]+=1
    try:check_marginals(count)
    except AssertionError as exc:assert str(exc)=='site marginal'
    else:raise AssertionError('mass perturbation escaped')
    print('FAIL, deliberate one-unit transfer across marginal bins, detected by integer row test')
    count[0][0][0]+=1;count[0][1][1]-=1
    loc,second,single=quantile_moments()
    gap=rate_gap(count,rows,loc,second)
    assert gap.lower>D('.0011') and gap.upper<D('.0012')
    assert single.lower>0
    print('Single rate:',single)
    print('Exact-marginal excess for this trial:',gap)
    print('FAIL, same gap exceeds 0.0012:',gap.upper<D('.0012'))
    # At fixed laws the shift correction is exactly delta*(m_block-2z)-delta^2.
    shift=SHIFT[0];mean=sum((a*b for a,b in zip(rows[0],loc)),P(0))/(DEN*W[0])
    delta=P('.04')
    altered=gap+delta*(mean-2*shift)-delta.square()
    assert altered.upper<0
    print('FAIL, same trial with agreement shift larger by .04 still has positive excess:',altered)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    run()
