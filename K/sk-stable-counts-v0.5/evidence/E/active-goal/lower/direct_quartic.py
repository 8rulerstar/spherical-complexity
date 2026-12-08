"""[수치만] Independent half-line direct integration for selected finite-overlap trials."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import roots_laguerre
from scipy.optimize import root
P=Path(__file__).absolute().parent
rows=list(csv.DictReader((P/'quadrature-40.csv').open()))
# Exponential half-line quadrature uses no terminal cutoff. Form moments including
# separate polynomial terms at each site, rotate neither Gaussian coordinate.
z,w=roots_laguerre(96);dw=np.log(w)+z
def check(e,b,k0,q,k):
    x=b+z*.28;weight=dw+np.log(.28)
    psi=(((x-b)-2.3)**2-1.82)**2;m=2*e;M=2-m-1e-5+m*m
    def one(s,full=False):
        a=weight-(x-e)**2/2-.5*np.log(2*np.pi)+s[0]*x+s[1]*x**2-k0*psi
        zz=np.exp(a);pp=zz/zz.sum();E=np.array([pp@x,pp@(x*x)])
        return (np.log(zz.sum()),pp@psi) if full else E-[m,M]
    fit=root(one,[2.,-.3]);assert max(abs(one(fit.x)))<1e-7
    l0,g0=fit.x;pr,Y=one(fit.x,True);J=np.log(2)-e*e/2+pr-l0*m-g0*M+k0*Y
    def chk(t,ret=False):
        a,c,l,g=t;rs=[];ms=[];ss=[]
        for r,h in ((q,a),(-q,c)):
            diff=x-h
            logp=-(diff[:,None]**2-2*r*diff[:,None]*diff+diff**2)/(2*(1-r*r))-np.log(2*np.pi)-.5*np.log(1-r*r)
            ww=weight+l*x+g*x*x-k*psi;den=np.exp(logp+ww[:,None]+ww)
            row=den.sum(axis=0);out=row/row.sum()
            rs.append(np.log(row.sum()));ms.append(out@x);ss.append(out@(x*x))
        frac=np.array([(1+q)/2,(1-q)/2])
        if ret:return np.log(2)-frac@np.log(frac)-(a*a+c*c)/2+frac@rs-2*l*m-2*g*M+2*k*Y-2*J
        return np.r_[ms[0]-2*a,ms[1]-2*c,frac@ms-m,frac@ss-M]
    opt=root(chk,[1.,.55,l0,g0],tol=1e-11);assert max(abs(chk(opt.x)))<1e-7
    return J,chk(opt.x,True)
with (P/'quartic-direct.csv').open('w') as f:
    out=csv.writer(f);out.writerow(('e','b','single_k','q','J_laguerre','dual_laguerre','delta_J','delta_dual'))
    for row in rows:
        e,b,k0,q,k=map(float,(row[i] for i in ('e','b','one_k','q','pair_k')))
        if (e,b,k0) not in ((.75,.04,.015),(.7507,.08,0),(.751,.1,0)):continue
        j,v=check(e,b,k0,q,k);ds=j-float(row['J']),v-float(row['quartic_dual_min'])
        assert abs(ds[0])<3e-7 and abs(ds[1])<3e-6,(e,b,q,ds)
        out.writerow((e,b,k0,q,j,v,*ds))
