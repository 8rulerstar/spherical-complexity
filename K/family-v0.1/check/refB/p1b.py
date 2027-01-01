# P1: sigma_tau closed form (4.3) vs definition (4.1) [direct: Hessian of conditional mean by exact formula AND by finite differences], (4.4), (4.9), (3.3),(3.4)
from core import *
mp.dps=90
def gfun(xi,src):
    # g(Y)=N E[f(Y) l], l = sum c f(x0)+om.grad f(x0)
    return lambda Y: sum(c*xi(0,dot(Y,x0))+xi(1,dot(Y,x0))*dot(om,Y) for x0,c,om in src)
mx={}
def upd(k,v):
    v=abs(v); mx[k]=max(mx.get(k,0),v)
for a,rho in [(3,'.3'),(5,'.5'),(6,'.7'),(12,'.4'),(3,'.1'),(3,'.9')]:
    w,ua=wconst(a); rho_=mpf(rho); t0=sqrt(ua/(1-rho_)); va=(1-rho_)*(a-1); al=(1-rho_)/a
    h0=(1-ua)/(a*t0)+(1-rho_)*t0
    for b in [10240,163840,10**8]:
        xi=Fam(a,rho,b); eT0,en9=branch_pts(xi)
        for lab,e in [('T0',eT0),('n.9',en9)]:
            if e is None: print(a,rho,b,'no T=0 below n=.9'); continue
            D=data(xi,1-e); p=D['p']; t,m,be,b0,M=D['t'],D['m'],D['be'],D['b0'],D['M']; sE=be+M; v=D['v']; ap=D['a']
            tau=[mpf(1),mpf(0)]; z=[p,sqrt(p-p*p)]; x=[tau[0]-z[0],tau[1]-z[1]]
            omz=[t/p*z[i]-sE*x[i] for i in range(2)]
            src=[(tau,be,[M*x[0],M*x[1]]),(z,b0-be,omz)]
            g=gfun(xi,src)
            # check source reproduces data: g(tau)=E, grad g(tau)=y tau
            hh=mpf(10)**-30
            d2=(g([1,hh])-2*g([1,0])+g([1,-hh]))/hh**2       # second derivative in direction e=(0,1) at tau
            upd('g(tau)-E',g(tau)-D['E']); upd('g(z)-h',g(z)-D['h'])
            sig_def=d2-D['y']+m*(D['B']-v*v*(p-p*p)/(ap-ap*ap))
            sig_43=v*p*(t+m+e*b0+2*t*e/p)-1/m-m*v*v*p*e/(ap*(1-ap))
            upd('sig rel diff',(sig_def-sig_43)/sig_43)
            R=D['R']
            upd('(eps sig+rho t0)/(eps+R e^-R)',(e*sig_43+rho_*t0)/(e+R*exp(-R)))
            assert sig_43<0 and t*t*v<1
            upd('t^2v max',t*t*v)
            # (4.9)
            n=D['n']; y=D['y']; E=D['E']; X1=D['X1']; B=D['B']
            Sig=mpf(1)/2+theta(B,y)-((1+B)*E*E-2*E*y+X1*y*y)/(X1*(1+B)-1)/2
            cS=log(rho_)/2+w/4-h0**2/(2*al)
            upd('(4.9) resid/(eps+1/R+Re^-R/n^2)',(Sig-D['T']-log(1/e)/2-cS)/(e+1/R+R*exp(-R)/n**2))
            assert Sig>D['T']
            # (3.3),(3.4) derivative by central difference
            dd=e*mpf(10)**-25
            Dp=data(xi,1-e-dd); Dm=data(xi,1-e+dd)
            Te=(Dp['T']-Dm['T'])/(2*dd); Ee=(Dp['E']-Dm['E'])/(2*dd); ne=(Dp['n']-Dm['n'])/(2*dd)
            s=1/n**2; err=(e+1/R+b*exp(-R))*(1+s)
            upd('(3.3) resid/err',(e*Te-(s-mpf(1)/2))/err); upd('(3.4) resid/err',(t0*Ee-(mpf(1)/2-s))/err)
            upd('T_eps+beta E_eps rel',(Te+be*Ee)/Te)
            assert ne>0 and Te>0 and Ee<0
            # (1.15)
            upd('(1.15) resid/(eps^2+eps/R+e^-R)',(E-h0-rho_*t0/R-e/(2*t0))/(e*e+e/R+exp(-R)))
for k,v in mx.items(): print(k,mp.nstr(v,4))
