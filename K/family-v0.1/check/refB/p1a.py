# P1: (1.16) T expansion, (1.8) exact, (2.x) confinement, (2.11)
import sys
from core import *
mp.dps=80
def H(x): return (1-exp(-x)-x*exp(-x))/(1-exp(-x))**2
worst=0
for a,rho in [(3,'.3'),(3,'.5'),(5,'.5'),(6,'.7'),(12,'.4'),(5,'.2'),(3,'.1'),(3,'.9')]:
    w,ua=wconst(a); rho_=mpf(rho); t0=sqrt(ua/(1-rho_)); va=(1-rho_)*(a-1)
    for b in [2560,10240,163840,10**7,10**10]:
        xi=Fam(a,rho,b)
        try: eT0,en9=branch_pts(xi)
        except AssertionError as ex: print(a,rho,b,'branch fail',str(ex)[:80]); continue
        for lab,e in [('T0',eT0),('mid',(eT0+en9)/2),('n.9',en9)]:
            D=data(xi,1-e); R=D['R']; n=D['n']; s=1/n**2
            Tlim=log(R)/2-mpf(1)/2-s/2-log(n)-w/4
            rT=D['T']-Tlim-(1+w)/R
            ratio=rT/(e+R**-2+R*exp(-R)*s)
            # exact (1.8)
            ap=D['a']; k=b-1; pi=D['p']**(b-1)
            dl=lambda j:((1-D['p']**j)/(j*e)-D['p']**(j-1))/e
            D1=(D['X1']-D['X'])/e; Del=(D1-ap)/e
            Kk=rho_*D['t']**2*dl(b)*n**2
            T18=log(R)/2-log(n)+log(D['B']/(b*(1-ap)))/2-D['t']**2*(1-rho_)*dl(a)/2-Kk*s/2-(1-D1)/(2*(1-ap))+e*Del/(2*(1-ap))+e*(1-D1)/(2*(1-ap)**2*D['t']**2)
            # confinement (2.2)-(2.5)
            sig=-log(pi); th=D['m']/D['t']
            W=(D['E']-D['h'])/e
            c22=log(D['t']/D['m'])/2-(1-th)*Kk*s/2-D['T']     # >=0
            tmin=exp(1)*(1-rho_)/(8*sqrt(2)*a); c1=rho_*tmin**2/(1+va/(rho_*k))
            c25=s-c1*k/(1+sig)**2   # >=0
            c24=log(1+sig)/2+log(s)/2+va/(2*rho_*k)-log(D['t']/D['m'])/2  # >=0
            c26=(mpf(10)/3*log(1+sig)+mpf('4.68'))-s   # >=0 if T>=0 (needs b>=b_2)
            Rlow=mpf(2)/3*(sqrt(c1*k/(mpf(5)/3*log(k)+mpf('4.68')))-1)
            R0=n**2*exp(1+w/2+s)
            print(a,rho,b,lab,'R=%s n=%s T=%s  T-Tlim-(1+w)/R=%s ratio=%s | (1.8)res=%s | c22=%s c24=%s c25=%s c26=%s R-Rlow=%s 2logR-s=%s R/R0=%s (T-Tlim)R=%s'%tuple(mp.nstr(x,4) for x in (R,n,D['T'],rT,ratio,T18-D['T'],c22,c24,c25,c26,R-Rlow,2*log(R)-s,R/R0,(D['T']-Tlim)*R)))
            if lab=='T0':
                s_pred=log(b)/2+log(log(b))/2+log(rho_*t0**2/2)/2-1-w/2
                print('    (2.11): s*-pred=%s   R*/(t0 sqrt(2 rho b/log b))=%s'%(mp.nstr(s-s_pred,4),mp.nstr(R/(t0*sqrt(2*rho_*b/log(b))),5)))
