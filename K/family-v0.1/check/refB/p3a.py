# P3: D1' limit function (via exact model with hg=0), (4.1) decomposition, R' (4.6), constants of (5.4), Sig11
import sys, random
from c3lib import *
a,rho,b=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]); mp.dps=int(sys.argv[4]) if len(sys.argv)>4 else 120
random.seed(1)
xi=Fam(a,rho,b); C=consts(xi); w=C['w']; ka=kappa_a(w)
eT0,en9=branch_pts(xi)
for lab,e in [('T0+',eT0*(1+mpf(10)**-6)),('n.9',en9)]:
    D=data(xi,1-e); R=D['R']; n=D['n']
    mx=0; mxb=0
    for it in range(40):
        kap=mpf(random.uniform(-.25,.25)); sig=mpf(random.uniform(-2,2)); eta=mpf(random.uniform(-3,3)); r=mpf(random.uniform(-.5,.5))*sqrt(1-2*kap)*(C['L0']-2)*2
        k,yp,hp,lp,rp=scaled(xi,D,C,kap,sig,eta,r)
        dif=Tex(xi,D,k,yp,hp,lp,rp)-D['T']-Phi0(n,kap,sig,eta,r,C)
        mx=max(mx,abs(dif)*R)
    # base point value
    k,yp,hp,lp,rp=scaled(xi,D,C,mpf(0),mpf(0),mpf(0),mpf(0)); base=Tex(xi,D,k,yp,hp,lp,rp)-D['T']
    out=[]
    for kap in [-ka,mpf(1)/5]:
        U=Dual(xi,D,D['p']+kap*e)
        # (4.1) and R' on random data (no constraint)
        m41=0; mR=mpf(10)
        for it in range(30):
            sig=mpf(random.gauss(0,2)); eta=mpf(random.gauss(0,3)); r=mpf(random.gauss(0,1)); hg=mpf(random.gauss(0,3))
            k,yp,hp,lp,rp=scaled(xi,D,C,kap,sig,eta,r,hg)
            hgv,Q41,Qred=U.Qparts(yp,hp,lp,rp)
            Tdir=Tex(xi,D,k,yp,hp,lp,rp); mu=lp/sqrt(D['p'])-U.cmu*rp
            Qdir=2*(1+theta(D['B'],yp)+theta(D['v'],mu)+log((D['p']-k*k)/(D['a']-xi(1,k)**2))/2-Tdir)
            m41=max(m41,abs(Q41/Qdir-1)); mR=min(mR,Qdir/(hgv**2+Qred)-1+U.vth)
        out.append('kap=%s: vth=%s (4.1)relres=%s min[Q/(hg^2+Qred)-(1-vth)]=%s Sig11 rel=%s Z12=%s epsv chk=%s | Psitot=%s psi=%s (Psitot-psi)/eps=%s c1=%s | epsCH/t0=%s sqrt(eps)Cr/pred=%s chB=%s'%tuple(mp.nstr(x,4) for x in (kap,U.vth,m41,mR,U.Sig11_cov/U.Sig11-1,U.Z12,max(abs(U.epsv_cov[i]-U.epsv[i]-(U.sd if i==3 else 0)) for i in range(5))/U.sd,U.Psitot,psi(kap,w),(U.Psitot-psi(kap,w))/e,(1-2*kap)*(1+2*w*kap)**2/(2*xi.rho*C['t0']**2),e*U.CH/C['t0'],sqrt(e)*U.Cr/(-2*kap*C['t0']/sqrt(1-2*kap)),U.chh*D['B'])))
    print(a,rho,b,lab,'R=%s n=%s eps=%s | D1prime: R*max|Phi_ex(hg=0)-Phi0|=%s  base=%s'%tuple(mp.nstr(x,4) for x in (R,n,e,mx,base)))
    for o in out: print('   ',o)
