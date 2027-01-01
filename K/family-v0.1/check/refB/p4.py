# Theorem F' direct test: (C0),(C1),(C3) from the definitions at one (a,rho,b); (C2) is in p2a.py
import sys, random, math
from c3lib import *
import numpy as np
from scipy.optimize import minimize
a,rho,b=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]); labs=sys.argv[4].split(',') if len(sys.argv)>4 else ['T0+','mid','n.9']
kap1_override=sys.argv[5] if len(sys.argv)>5 else None
mp.dps=50
xi=Fam(a,rho,b); C=consts(xi); w=C['w']; ka=kappa_a(w) if kap1_override is None else mpf(kap1_override)
eT0,en9=branch_pts(xi)
if eT0 is None: print(a,rho,b,'NO T=0 point with n<.9 on near branch'); sys.exit()
import os; mp.dps=int(float(b*en9)/2.3*float(os.environ.get("DPSF","1")))+45
xi=Fam(a,rho,b); C=consts(xi); eT0,en9=branch_pts(xi)
random.seed(3)
def nm(f,u0,it=400):
    r=minimize(lambda u:-float(f(u)),u0,method='Nelder-Mead',options=dict(maxiter=it,xatol=1e-9,fatol=1e-14))
    r=minimize(lambda u:-float(f(u)),r.x,method='Nelder-Mead',options=dict(maxiter=it,xatol=1e-10,fatol=1e-15))
    return -r.fun,r.x
for lab in labs:
    e={'T0+':eT0*(1+mpf(10)**-6),'n.9':en9,'mid':(eT0+en9)/2}[lab]
    D=data(xi,1-e); p=D['p']; sv2=2*sqrt(D['v']); gapla=D['la']-sv2; T=D['T']
    # (C0)
    t,m,v,ap=D['t'],D['m'],D['v'],D['a']
    sigtau=v*p*(t+m+e*D['b0']+2*t*e/p)-1/m-m*v*v*p*e/(ap*(1-ap))
    C0=(T>0 and D['b0']>0 and sigtau<0 and D['n']<1 and t*t*v<1)
    # (C1)
    sp=sqrt(p); mx1=-mpf(10); mxq=-mpf(10); Lend=None
    rs=['.02','.05','.1','.2','.3','.4','.5','.6','.7','.8','.9','.95','.98','.99','.999','.99999']
    for sg in (1,-1):
        for r_ in rs:
            r=sg*mpf(r_); z=[sp,mpf(0)]; z2=[sp*r,sp*sqrt(1-r*r)]
            L1=Kexp(xi,[z,z2],[D['h'],D['h']],[[D['la']*x for x in z],[D['la']*x for x in z2]],[D['la'],D['la']])
            mx1=max(mx1,L1); mxq=max(mxq,L1/r**2)
            if sg==1 and r_=='.99999': Lend=L1
    # (C3) U1, U2
    res={}
    for name,kap,sgn in [('U1',-ka,-1),('U2',mpf(1)/5,1)]:
        k=p+kap*e; cmu=k/(sp*sqrt(p-k*k))
        def f(u):
            sig,etan,dmu,rr=mpf(float(u[0])),mpf(float(u[1]))**2,mpf(float(u[2]))**2,mpf(float(u[3]))**2
            yp=sqrt(D['B'])*(D['n']+1/D['n']+D['n']*sig); hp=D['h']-e*etan; mu=sv2+gapla*dmu; rp=sgn*sqrt(e*C['va'])*rr
            return Tex(xi,D,k,yp,hp,sp*(mu+cmu*rp),rp)-T
        best=-1e9; bx=None
        for u0 in [[0,0,1,0],[0.3,.3,1.3,.3],[-.5,.1,.5,.5],[-.1,0,1,0],[.1,.05,1,.05]]:
            val,x=nm(f,u0)
            if val>best: best=val; bx=x
        res[name]=(best,[bx[0],bx[1]**2,bx[2]**2,bx[3]**2])
    # U0: kappa in [-ka,1/5], rho'=0, mu>=2 sqrt v, c(h',mu)>=0 (use h'<=h_+(mu))
    lo=-ka; hi=mpf(1)/5
    def f0(u):
        kap=(lo+hi)/2+(hi-lo)/2*mpf(math.sin(float(u[0]))); sig=mpf(float(u[1])); mu=sv2+gapla*mpf(float(u[2]))**2
        hpl=hplus(xi,D,mu)
        if hpl is None: return mpf(-1e6)
        hp=hpl-e*mpf(float(u[3]))**2; k=p+kap*e
        return Tex(xi,D,k,sqrt(D['B'])*(D['n']+1/D['n']+D['n']*sig),hp,sp*mu,mpf(0))-T
    th0=math.asin(float(-((lo+hi)/2)/((hi-lo)/2)))
    best0=-1e9; b0x=None
    for u0 in [[th0,0,1,0],[-1.5,0.2,1.1,.2],[1.5,-.2,.9,.2],[th0+.5,.5,1.5,.5]]:
        val,x=nm(f0,u0)
        if val>best0: best0=val; b0x=x
    rnd=max(float(f0([random.uniform(-1.57,1.57),random.gauss(0,1)*10**random.uniform(-3,.5),abs(1+random.gauss(0,1)*10**random.uniform(-3,0)),0])) for _ in range(50))
    kap0=float((lo+hi)/2+(hi-lo)/2*math.sin(b0x[0]))
    print(a,rho,b,lab,'R=%.2f n=%.4f T=%.3e eps=%.3e | C0=%s sig_tau*eps=%.4f t2v=%.4f | C1: max L1=%.3e max L1/r^2=%.5f L1(r=.99999)=%.5f | U1-T=%.6f at(sig,eta-,dmu,r)=%s  U2-T=%.6f at %s  U0-T=%.3e at kap=%.2e (random surface max %.3e) | psi(-ka)=%.6f psi(.2)=%.6f ka=%.4f'%(float(D['R']),float(D['n']),float(T),float(e),C0,float(sigtau*e),float(t*t*v),float(mx1),float(mxq),float(Lend),res['U1'][0],np.round(res['U1'][1],3),res['U2'][0],np.round(res['U2'][1],3),best0,kap0,rnd,float(psi(-ka,w)),float(psi(mpf(1)/5,w)),float(ka)),flush=True)
