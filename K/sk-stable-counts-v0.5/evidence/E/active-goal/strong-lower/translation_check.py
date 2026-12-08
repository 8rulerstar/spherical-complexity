"""Independent half-line quadrature for translated one-site data and all majorizing quartic trials."""
from pathlib import Path
import csv,math
from fractions import Fraction as F
from bisect import bisect_left
import numpy as np
from scipy.special import roots_laguerre,logsumexp
from scipy.optimize import brentq
P=Path(__file__).absolute().parent
families=[('0',.75,.001,.025,-.3549,.7505),('1',.752,.013,.041,-.33931,.752),('2',.7522,.024,.04,-.33485,.7522),('3',.7526,.04,.039,-.32684,.7526),('4',.7528,.05,.038,-.32309,.7528)]
x0,w0=roots_laguerre(134);base=np.log(w0)+x0+np.log(.20)
with (P/'translation-check.csv').open('w') as out:
 write=csv.writer(out);write.writerow(['family','side','e','b','J','covered_to','panels','quartic_midpoints','max_excess_on_midpoints'])
 for f,R,B,K,G,Rlast in families:
    x=B+.20*x0;psi=((x-B-2.3)**2-1.82)**2
    def one(l):
        wt=base-(x-R)**2/2-.5*np.log(2*np.pi)+l*x+G*x*x-K*psi
        pp=logsumexp(wt);return np.exp(wt-pp),pp
    l=brentq(lambda l:one(l)[0]@x-2*R,.5,3,xtol=2.e-15)
    pp,lp=one(l);M0=pp@(x*x);Y=pp@psi;v=M0-4*R**2
    J0=np.log(2)-R*R/2+lp-l*2*R-G*M0+K*Y
    for side,e in [('left',.75),('right',Rlast)]:
        if f=='0' and side=='left':continue
        tag=f'family-{f}-{side}'
        b=B+2*(e-R);J=J0+R*R-e*e;M=v+4*e*e
        rows=list(csv.DictReader((P/(tag+'-trials.csv')).open()));Q=[F(r['q']) for r in rows]
        path=list(csv.DictReader((P/(tag+'-primary.csv')).open()))
        re=list(csv.DictReader((P/(tag+'-replay.csv')).open()));end=F(0)
        for pane in (path,re):
            prev=F(0)
            for r in pane:
                assert F(r['q_lo'])==prev<F(r['q_hi']) and float(r['upper'])<0;prev=F(r['q_hi'])
            if end:assert end==prev
            end=prev
        scores=[]
        # Colored cells contain the proposed correlated quartic dual parameters.
        for p in path:
            if p['method']!='quartic':continue
            q=(F(p['q_lo'])+F(p['q_hi']))/2;i=bisect_left(Q,q)
            w=float((q-Q[i-1])/(Q[i]-Q[i-1]))
            a,z,l1,g1,k=[float(rows[i-1][n])+w*(float(rows[i][n])-float(rows[i-1][n])) for n in ('p','m','l','g','k')]
            q=float(q);fra=(1+q)/2;S=np.log(2)-fra*np.log(fra)-(1-fra)*np.log(1-fra)-4*l1*e-2*g1*M+2*k*Y-2*J
            xx=b+.20*x0;prod=base+l1*xx+g1*xx**2-k*((xx-b-2.3)**2-1.82)**2
            for zz,r in ((a,q),(z,-q)):
                dist=xx-zz
                s=prod[:,None]+prod-(dist[:,None]**2-2*r*dist[:,None]*dist+dist**2)/(2*(1-r*r))-np.log(2*np.pi)-.5*np.log(1-r*r)
                lp=logsumexp(s);mean=np.exp(s-lp).sum(axis=0)@xx
                S+=-zz**2/2+(1+r)*lp/2+(mean-2*zz)**2/2
            scores.append(S)
        # Half-line quadrature slows near correlations of absolute value .99.
        # Test the sign directly, allowing only a 1e-6 quadrature discrepancy.
        assert J>.0003281 and max(scores)<1.e-6,(tag,J,max(scores))
        write.writerow([f,side,e,b,J,end,len(path),len(scores),max(scores)])
        print(tag,J,end,len(path),len(scores),max(scores),flush=True)
