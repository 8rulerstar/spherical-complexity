"""Finite endpoint checks along translates of calibrated quartic one-site laws."""
import sys,math,csv
from pathlib import Path
from decimal import Decimal as D
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
from scipy.optimize import root,brentq
P=Path(__file__).absolute().parent;E=P.parents[1]
import strong,single4 as si
from flint import arb as A
sys.path.insert(0,str(E/'pair'))
from rescue import solve
families={'3':('.7526','.04','.039','.0003',''), '4':('.7528','.05','.038','.0004',''), '0':('.75','.001','.025','.004',''), '1':('.752','.013','.041','.001','-.0'), '2':('.7522','.024','.04','.001','-.0')}
def make(family,side,ref=None):
    txtR,txtB,txtK,txtSl,_=families[family];R,B,K,Sl=map(float,(txtR,txtB,txtK,txtSl))
    E0=(D('.7505') if family=='0' else D(txtR)) if side=='right' else D('.75'); btxt=str(D(txtB)+2*(E0-D(txtR)))
    e,b=float(E0),float(btxt)
    x,w=leggauss(85);x=B+(x+1)*(10-B)/2;w=w*(10-B)/2
    p=((x-B-2.3)**2-1.82)**2
    def one(l,g):
        s0=np.log(w)-.5*np.log(2*np.pi)-(x-R)**2/2+l*x+g*x*x-K*p
        lp=logsumexp(s0);wt=np.exp(s0-lp);return wt@x,wt@(x*x),wt@p,lp
    m0=2*R;M0=2-2*R-Sl+m0*m0
    fit=root(lambda s:np.array(one(*s)[:2])-[m0,M0],[1.8,-.35],tol=1e-12);g=round(fit.x[1],5)
    l=brentq(lambda l:one(l,g)[0]-m0,0,4,xtol=1e-15)
    _,M,Y,lp=one(l,g);v=M-m0*m0;J0=np.log(2)-R*R/2+lp-l*m0-g*M+K*Y
    l0=l+2*(e-R)*(.5-2*g);M=v+4*e*e;J=J0+R*R-e*e
    tag=f'family-{family}-{side}'
    def pars(ind):
        si.e,si.b,si.g,si.k=map(A,[txtR,txtB,str(g),txtK]);si.nodes.cache_clear()
        lr,gr,kr,mr,vr,yr,jr=si.params(ind,f'{l:.15g}')
        er=A(txtR);te=A(str(E0));c=2*(te-er)
        return lr+c*(A('.5')-2*gr),gr,kr,vr+4*te*te,vr,yr,jr+er*er-te*te
    stop='.998' if J>.008 else ('.999' if J>.00431 else ('.9993' if J>.00315 else ('.9997' if J>.00148 else '.99995')))
    if family=='4' and side=='right':stop='.9997'
    return {'tag':tag,'trials':tag+'-trials.csv','parameters':pars,'e':str(E0),'b':btxt,'stop':stop},(e,b,l0,g,K,v,M,Y,J)
def build(cfg,values):
    e,b,l,g,K,v,M,Y,J=values;tag=cfg['tag']
    x,w=leggauss(56);x=b+(x+1)*(9-b)/2;w=w*(9-b)/2
    psi=((x-b-2.3)**2-1.82)**2
    s=x[:,None]+x, x[:,None]**2+x*x, psi[:,None]+psi
    dif=(x[:,None]-x)**2
    W=np.log(w)[:,None]+np.log(w)-np.log(2*np.pi)
    qs=[*(np.arange(500)*.002+.001),.9993,.9995,.9997]
    xp=np.array([e,e,l,g,K]);xb=xp[:4].copy()
    with (P/cfg['trials']).open('w') as f:
        wr=csv.writer(f);wr.writerow(['q','p','m','l','g','k','bp','bm','bl','bg','numeric_score'])
        for q in qs:
            xb,_,er=solve(e,b,M,q,xb);assert er<1e-7
            frac=np.array([(1+q)/2,(1-q)/2])
            def eq(t,score=False):
                zp,zm,ll,gg,kk=t;ls=[];mom=[];pot=W+ll*s[0]+gg*s[1]-kk*s[2]
                for z,r in ((zp,q),(zm,-q)):
                    h=pot-.5*np.log(1-r*r)-(s[0]-2*z)**2/(4*(1+r))-dif/(4*(1-r))
                    lp=logsumexp(h);wt=np.exp(h-lp).sum(axis=0);ls.append(lp);mom.append([wt@x,wt@(x*x),wt@psi])
                if score:return np.log(2)-frac@np.log(frac)-(zp*zp+zm*zm)/2+frac@ls-4*ll*e-2*gg*M+2*kk*Y-2*J
                return np.r_[mom[0][0]-2*zp,mom[1][0]-2*zm,frac@np.array(mom)-[2*e,M,Y]]
            if q<(.995 if tag.startswith('family-4-') else .989):
                fit=root(eq,xp,tol=1e-10);assert max(abs(eq(fit.x)))<1e-7
                xp=fit.x
                if xp[3]+2*1.82*xp[4]>-.002:
                    # Fit a lower quartic until the log density remains concave.
                    kv=xp[4]
                    for _ in range(80):
                        kv*=.98
                        t=root(lambda z:eq(np.r_[z,kv])[:4],xp[:4],tol=1e-10)
                        if t.x[3]+2*1.82*kv<-.001:
                            xp=np.r_[t.x,kv];break
                    assert xp[3]+2*1.82*xp[4]<0
                if xp[4]<.0005:xp=np.r_[xb,0.]
                val=eq(xp,True)
            else:val=np.nan
            wr.writerow([f'{q:.6f}',*xp,*xb,val])
    print(tag,values,'stop',cfg['stop'],flush=True)
if __name__=='__main__':
    cfg,v=make(sys.argv[1],sys.argv[2])
    if sys.argv[3]=='propose':build(cfg,v)
    else:strong.run(sys.argv[3]=='replay',cfg)
