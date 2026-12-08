"""Recheck three retuned scalar-Gibbs upper bounds with an operation-count rounding budget."""
from certify import *
from tighter import step
from math import comb
import importlib.util
sx=importlib.util.spec_from_file_location('weakdecode',D/'energy-neighbors'/'certify.py');weak=importlib.util.module_from_spec(sx);sx.loader.exec_module(weak)
M.next_step=step
rows=[['.760','5.30596','.351002','.537821','.036202','.000340615','.50509','2.095','.35869255451929','1.67567610569261'],
['.762','7.42227','.235377','.421557','.01610','.000234840','.523831','2.40642','.36614549445330','1.69668308938785'],
['.763','14.22215','.09965','.2711','.00445','.0000801','.568','2.845','.36985977549720','1.70733107724778']]
for row in rows:
    e=row[0];B,qs,cs=path(e,'refined');P=rec(e,'refined',820,A(0),B/2)
    calc=weak.compute(row,P.upper());lower=weak.compute(row,P.lower())
    print(e,'thermal',P.lower(),P.upper(),'decoder combined',calc['upper'].upper(),'deficient',calc['rare'].upper(),'credit',calc['credit'].lower(),flush=True)
    assert P.upper()-P.lower()<A('1e-8')
    assert lower['upper']>A({'.760':'.025246','.762':'.012999','.763':'.003559'}[e])
    if e=='.760':
        k=8;b=B/8;L=A('.211420');f=A('.0002521662');z=A('.0008504641');theta=A('.036202');p0=A('.000340615');K=A('2.001')
        Q=qs[-1];g=2*(f-f*f/L)
        raw=rec(e,'refined',820,z,b,k)-k*f*z.log()-2*comb(k,2)*g*b*b*(1-g-Q)
        raw+=k*(f*(f/L).log()-f+(2*b*K+1/(2*(1-f/L)))*f*f/L)
        m=2*A(e);d=2-m;u=A('.2789214');ell=A('1.3803347');s=A('.7965575');gam=-u*u/(2*(1+u)*d);prec=1-2*gam;rt=prec.sqrt();t=ell/rt
        baseline=(2*cdf(t)).log()-prec.log()/2+ell*ell/(2*prec)+m*m/4-ell*m-gam*(m*m+d*(1+u))-(u.log1p()-u+u*u/2)/2
        def lap(j):
            v=-2*b*j
            return (v*ell/prec+v*v/(2*prec)).exp()*cdf(t+v/rt)/cdf(t)
        co=A(1);ss=A(0)
        for j in range(18):
            ss+=co*lap(j);co*=-s/(j+1)
            if j==16:save=ss.upper()
        small=baseline+ss.lower().union(save).log()+L*s
        cross=4*K*k*b*theta*p0*f/L;rich=raw-calc['credit']+cross
        best=max(rich.upper(),small.upper(),calc['rare'].upper())
        print('same tree, longer path on .760, rich',rich.lower(),rich.upper(),'Laplace deficient',small.upper(),'weak deficient',calc['rare'].upper(),'overall',best,flush=True)
        assert best<A('.025235') and (max(rich.lower(),small.lower(),calc['rare'].lower())>A('.025232'))
    else:
        best=calc['upper'].upper()
    caps={'.760':('.02523367168','.025232'),'.762':('.013000876316','.012999'),'.763':('.003560241863','.003559')}
    target,changed=map(A,caps[e])
    anchor=rich.lower() if e=='.760' else lower['upper'].lower()
    assert best<target and anchor>changed
    print(e,'true endpoint',target,'passes; altered upper',changed,'fails with enclosed trial above',anchor,flush=True)
