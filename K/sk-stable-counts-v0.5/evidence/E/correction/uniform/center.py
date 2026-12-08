"""Uniform interior-variance Taylor comparison, including the limit of zero slack."""
from fractions import Fraction as F
from pathlib import Path
import sys
HERE=Path(__file__).absolute().parent
E=HERE.parents[1]
sys.path[:0]=[str(E/'map/center'),str(E/'lower/exact')]
import central as old
import recheck as alt
from flint import arb as A, arb_series as S, ctx
from verify import calc_row,entropy,log2
from multiprocessing import Pool
import csv, os
# Primary quadrature uses an Owen integral. Replay uses Plackett's sine transform.
def rat(x):
    x=F(x);return A(x.numerator)/x.denominator
TLO,THI=F('1.39'),F('1.87')
SLACK_MAX=F('.000001')
QMAX=F('.1')
def parameters(t,eps):
    tail=old.normal(t)/old.cdf(t);u=t+tail
    V=1-tail*u
    m=2*(2-eps)/(1+(1+4*(2-eps)*V/(u*u)).sqrt())
    e=m/2;v=2-m-eps;beta=u/m
    g=(1-beta*beta)/2;l=t*beta-e
    j=(2*old.cdf(t)).log()-beta.log()+(1-t*tail-v)/2-e*e
    return e,v,l,g,j
def score(x,prm,n,replay):
    e,v,l,g,J=prm;M=4*e*e+v;q=S([x,1],prec=n)
    shift=e*v/(2-v)
    l=l+(A('.54')-A('.8')*(e-A('.70')))*q*q
    g=g+(e-1)*q*q
    assert g[0]<0
    ans=log2-4*e*l-2*g*M-2*J
    for r in (q,-q):
        z=e+shift*r+(e-1)*r*r;u=1+r
        if not replay:
            ans+=-u/2*(u/2).log()+calc_row(z,r,l,g,n)
            continue
        den=(1-2*g*u)*(1-2*g*(1-r));scale=1-2*g*(1-r*r)
        sig=(scale/den).sqrt();mean=(z+u*l)/(1-2*g*u)
        p,dy=alt.orth(mean/sig,r/scale)
        lf=(2*g*z*z+2*z*l+u*l*l)/(1-2*g*u)-den.log()/2+p.log()
        resid=mean-2*z+u/(1-2*g*u)*dy/(2*sig*p)
        ans+=-u/2*(u/2).log()-z*z/2+u*lf/2+resid*resid/2
    return ans
def check(lo,hi,replay):
    t=rat(lo).union(rat(hi));eps=A(0).union(rat(SLACK_MAX))
    prm=parameters(t,eps);e,v,l,g,j=prm
    if not (-g>0 and -g<A('.348') and j>2*entropy(A('.001'))):return None
    order,parts=(12,7) if replay else (10,8)
    coeff=score(A(0),prm,order,replay);qmax=rat(QMAX)
    # Exact constant and odd terms vanish. K/2 multiplies q^2 separately.
    bound=coeff[4]+sum(coeff[i].upper().max(A(0))*qmax**(i-4) for i in range(6,order,2))
    if not bound<0:return None
    hi4=bound
    for i in range(parts):
        q=rat(QMAX*i/parts).union(rat(QMAX*(i+1)/parts))
        rem=score(q,prm,order+1,replay)[order]
        term=bound+rem.upper().max(A(0))*qmax**(order-4)
        if not rem.is_finite() or not term<A('-0.00001'):return None
        hi4=hi4.max(term)
    return float(hi4.upper()),float((-g).upper())
def batch(job):
    lo,hi,replay=job;ctx.prec=150 if replay else 115;ctx.cap=14
    stack=[(lo,hi)];rows=[]
    while stack:
        a,b=stack.pop()
        try:test=check(a,b,replay)
        except (ArithmeticError,ValueError,ZeroDivisionError):test=None
        if test is not None:rows.append((a,b,*test));continue
        assert b-a>F(1,10**8),(a,b)
        m=(a+b)/2;stack.extend([(m,b),(a,m)])
    return rows
def run(replay):
    pieces=43 if replay else 32
    t=[TLO+(THI-TLO)*k/pieces for k in range(pieces+1)]
    eps=A(0).union(rat(SLACK_MAX))
    assert parameters(rat(TLO),eps)[0]<rat('.70') and parameters(rat(THI),eps)[0]>rat('.74564469')
    found=[]
    with Pool(int(os.environ.get('CERT_WORKERS','4'))) as p:
        for part in p.imap(batch,[(a,b,replay) for a,b in zip(t,t[1:])]):found.extend(part)
    assert found[0][0]==TLO and found[-1][1]==THI and all(a[1]==b[0] for a,b in zip(found,found[1:]))
    print('replay',replay,'t boxes',len(found),'quartic residual upper',max(x[2] for x in found),'loss/eps upper',max(x[3] for x in found),flush=True)
    with (HERE/('center-replay.csv' if replay else 'center.csv')).open('w') as f:
        w=csv.writer(f);w.writerow(('t_lo','t_hi','quartic_residual_display_upper','minus_g_display_upper'));w.writerows(found)
    e,v,l,g,j=parameters(rat('1.5'),rat('.000001'));m=2*e
    k=-v*rat('.000001')*(2*m+rat('.000001'))/(2-v)
    q2=2*score(A(0),(e,v,l,g,j),3,replay)[2]
    assert q2.overlaps(k) and q2<0 and q2>-rat('.00001')
    boundary=parameters(rat('1.5'),A(0));z=2*score(A(0),boundary,3,replay)[2]
    assert z.contains(0) and z> -rat('.000000001')
    print('shifted curvature <= -0.00001 rejected at eps=1e-6',q2,'boundary second derivative',z,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run('--replay' in sys.argv)
