# quick checks: P3 psi table; P2 E2' scan of G; P2 (0.4); P3 lemma B (2.2)-(2.7), (1.3)
from core import *
from c2lib import Gfun, om
from c3lib import psi, kappa_a, consts
import numpy as np
mp.dps=40
print('psi table (a, w, kappa*, kappa_a, psi(-ka), psi(1/5), neg root)')
for a in (3,4,5,6,8,10,20,100):
    w,ua=wconst(a); ks=(1-w)/(2*w); ka=kappa_a(w)
    root=findroot(lambda k:psi(k,w),(-ks*mpf('1.2'),-ks*5),solver='anderson',tol=1e-20)
    print(a,mp.nstr(w,6),mp.nstr(ks,5),mp.nstr(ka,5),mp.nstr(psi(-ka,w),5),mp.nstr(psi(mpf(1)/5,w),5),mp.nstr(root,5))
# E2': sup_{1/4<=|c|<1} G at R=R0(n) (T_lim=0) and larger R, double precision
def G(c,R,n,w):
    r=(1-c)*R; N=n+1/n; er=np.exp(-r); Db=-np.expm1(-2*r)+2*r*er
    return .5*np.log1p(-c*c)+(w/2)*c*c/(1+c*c)-.5*np.log(-np.expm1(-2*r))+N*N*er*(-np.expm1(-r))/Db
cc=np.concatenate([np.linspace(.25,.999,1500),1-np.logspace(-3,-12,400),-np.linspace(.25,.9999,800)])
worst=[]
for w in (.05,.19,.3,.47,.59,.71,.9,.99):
    for n in (.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99):
        R0=n*n*np.exp(1+w/2+1/n**2)
        for fac in (1,1.2,2,5,30):
            R=R0*fac; g=G(cc,R,n,w); i=np.argmax(g); Tlim=.5*np.log(fac)
            worst.append((g[i],w,n,fac,R,cc[i],-(1/(4*n*n)+np.log(n)-n*n/4)-Tlim))
worst.sort(reverse=True)
print('E2 scan: largest sup_{|c|>=1/4} G over (w,n,R=fac*R0(n)); columns supG,w,n,fac,R,argmax c, G(1-)=-om-Tlim')
for x in worst[:6]: print('  ',' '.join('%.5g'%y for y in x))
print('  number of positive:',sum(1 for x in worst if x[0]>0),'of',len(worst))
# same but allowing T_lim=-C_T/R with C_T=2 (author: |T-T_lim|<=C_T/R, measured ~2)
bad=[]
for w in (.19,.3,.47,.59,.71):
    for n in (.3,.5,.7,.8,.9,.95):
        for R in (10,20,40,80,160,400,1000,1e4):
            if .5*np.log(R/(n*n*np.exp(1+w/2+1/n**2)))>=-2/R:
                g=G(cc,R,n,w); 
                if g.max()>0: bad.append((w,n,R,g.max(),cc[g.argmax()]))
print('with T_lim>=-2/R: positive sup G cases (w,n,R,sup,c):',[tuple(round(float(y),5) for y in x) for x in bad][:12],'count',len(bad))
# P2 (0.4) and P3 lemma B
mp.dps=80
mx={}
def upd(k,v): mx[k]=max(mx.get(k,0),abs(v))
for a,rho,b in [(3,'.3',10240),(3,'.3',163840),(5,'.5',163840),(6,'.7',10**6),(12,'.4',10**6),(5,'.1',10**6)]:
    xi=Fam(a,rho,b); C=consts(xi); eT0,en9=branch_pts(xi); rho_=mpf(rho); w=C['w']; t0=C['t0']; va=C['va']
    for e in (eT0,en9):
        D=data(xi,1-e); p=D['p']; R=D['R']; n=D['n']; S=1/n**2; om_=1/R
        zeta=p*D['la']-a*D['h']; upd('(0.4) rel',zeta/(rho_*(b-a)*p**(b-1)*(D['t']+p*D['b0']/b))-1)
        e1=(D['E']-D['h'])/e
        upd('(2.2)*R',(D['T']-(log(R)/2-log(n)-S/2-mpf(1)/2-w/4))*R)
        upd('(2.3)*R',(e1-((S+1)/t0+va*t0/2))*R)
        upd('(2.4a)/eps',(D['be']*e-t0)/e)
        g0=(D['y']-a*D['E'])/(b-a)
        upd('(2.5) csig /eps',(n*sqrt(D['B'])/(e*(b-a))-1/t0)/e)
        upd('(2.6)*R',(e1-g0/e-va*t0/2)*R)
        ga=g0*b/rho_-(b-a)*D['m']; upd('(2.7)/eps',(e*ga-t0)/e)
        d=(1-p**b)/(b*e)-p**(b-1); upd('(1.3) min(R,1/R)/7/d',min(R,1/R)/7/d)
        upd('S/(18 log 3R+35)',S/(18*log(3*R)+35))
for k,v in mx.items(): print(k,mp.nstr(v,4))
