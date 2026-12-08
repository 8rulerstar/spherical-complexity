"""[구간산술 인증] Published interval primitives and implicit scalar gates."""
from pathlib import Path
import csv
from decimal import Decimal
import hashlib
import os
import sys

ROOT=Path(__file__).absolute().parent
source=(ROOT.parent/'sources/sk-stable-counts-v0.3.3.tex').read_bytes()
assert hashlib.sha1(f'blob {len(source)}\0'.encode()+source).hexdigest()=='a6fc6c3c392ca59c7617bfb130e6defebc646ef5'
sys.path.insert(0,str(ROOT.parent/'field'))
from interval_normal import Interval as I, _density, _normal_cdf
P=I.point
D=Decimal

def params(t):
    f=_normal_cdf(t);s=_density(t)/f
    return s,1-s*(t+s),(2*f).ln()+s.square()/2

def zero(fn,lo,hi):
    a,b=D(lo),D(hi)
    assert fn(P(a)).upper<0<fn(P(b)).lower
    for _ in range(80):
        m=(a+b)/2
        val=fn(P(m))
        if val.upper<0: a=m
        elif val.lower>0: b=m
        else:raise ArithmeticError('root sign interval contains zero')
    return I(a,b)

def spectral(u,e):
    t=zero(lambda x:x+params(x)[0]-2*u,'.2','2')
    s,v,g=params(t)
    theta=u+(u.square()-1+v).sqrt()
    assert theta.lower>1
    penalty=(theta+1/theta-2).square()/4
    return g-u.square()+2*(u-s)*(u-e)-penalty

def row(e,ut,dt):
    E=P(e)
    t=zero(lambda x:params(x)[1]-2+2*E,'.1','1.2')
    s,_,g=params(t);b=2*E-t-s
    raw=g-E.square()
    # Below the critical margin the annealed rate increases but the D test fails.
    below=I(t.lower+D('.001'),t.upper+D('.001'))
    sb,vb,gb=params(below)
    assert (2*E-below-sb).upper<b.lower and (2*E+vb-2).lower>0 and (gb-E.square()-raw).lower>0
    above=I(t.lower-D('.001'),t.upper-D('.001'))
    sa,va,ga=params(above)
    assert (2*E-above-sa).lower>b.upper and (2*E+va-2).upper<0 and (raw-ga+E.square()).lower>0
    old=spectral(E,E);trial=spectral(P(ut),E)
    delta=P(dt);p=P('.763430096')
    pack= -delta*delta.ln()-(1-delta)*(1-delta).ln()+(p.square()-E.square())/(4*delta*(1-delta))
    lower=I(max(D(0),raw.lower),max(D(0),raw.upper))
    winner,which=min(((r,k) for r,k in [(old,'matched'),(trial,'auxiliary'),(pack,'packing')]),key=lambda pair:pair[0].upper)
    if which=='auxiliary': assert trial.upper<old.lower and trial.upper<pack.lower
    if which=='packing': assert pack.upper<trial.lower and pack.upper<old.lower
    width=winner-lower
    assert width.lower>=0
    return (e,t.lower,t.upper,b.lower,b.upper,raw.lower,raw.upper,lower.lower,lower.upper,ut,dt,winner.lower,winner.upper,width.lower,width.upper,which)

if __name__=='__main__':
    tx=zero(lambda x:params(x)[2]-(1-params(x)[1]/2).square(),'.4','1')
    tc=zero(lambda x:x+params(x)[0]+params(x)[1]-2,'1','1.2')
    ex=1-params(tx)[1]/2;bc=2*ex-tx-params(tx)[0]
    ec=(tc+params(tc)[0])/2
    assert D('.71872846605662')<ex.lower<ex.upper<D('.71872846605663')
    assert D('.67213297588087')<ec.lower<ec.upper<D('.67213297588089')
    assert D('.28609368627')<bc.lower<bc.upper<D('.28609368629')
    print('[구간산술 인증] transition',ec.lower,ec.upper,'endpoint',ex.lower,ex.upper,'endpoint margin',bc.lower,bc.upper)
    energies=['.675','.68','.69','.70','.71','.715','.718','.7187','.71872','.718728','.718729','.72','.74','.75','.76','.76317','.7634']
    dense={D(r['e']):r for r in csv.DictReader((ROOT/'curve.csv').open())}
    with (ROOT/'certified.csv').open('w') as out:
        w=csv.writer(out);w.writerow(('e','t_lo','t_hi','b_lo','b_hi','raw_lo','raw_hi','A_lo','A_hi','aux_u','pack_delta','U_lo','U_hi','width_lo','width_hi','trial'))
        for e in energies:
            key=min(dense,key=lambda q:abs(q-D(e)))
            assert abs(key-D(e))<D('1e-14')
            r=dense[key]
            ut=str(D(r['auxiliary_u']).quantize(D('1e-8')))
            dt=str(D(r['packing_delta']).quantize(D('1e-8')))
            res=row(e,ut,dt);w.writerow(res)
            if D(e)<ex.lower: assert res[5]>0
            if D(e)>ex.upper: assert res[6]<0
            print('[구간산술 인증]', e,'A',res[7],res[8],'upper',res[11],res[12], 'mutated feasibility and optimality FAIL')
    print('[구간산술 인증] endpoint > .718729 FAIL; endpoint > .718728 PASS')
