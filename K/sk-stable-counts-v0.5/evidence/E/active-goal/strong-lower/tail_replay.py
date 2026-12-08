"""Separate closed-form normal stop-loss integral for the terminal .7528 bound."""
from flint import arb as A
from translations import make
cfg,_=make('4','right')
lam,gam,k,M,v,Y,J=cfg['parameters'](True);b=A(cfg['b']);e=A(cfg['e'])
rho=A('.05');pi=A.pi()
p=J-A(2).log()+e*e/2+2*lam*e+gam*M-k*Y
nrm=lambda x:(-x*x/2).exp()/(2*pi).sqrt()
lowerCDF=lambda x:(x/A(2).sqrt()).erfc()/2
def F(x):return x*lowerCDF(x)-nrm(x)
Kfac=(lam*b+gam*b*b-k*(A('2.3')**2-A('1.82'))**2-p-e*rho).exp()*nrm(e+rho-b)
def run(take_mismatch):
    upper=[];tmax=A('.00015')
    for i in range(121):
        l=tmax*i/121;u=tmax*(i+1)/121;block=l.union(u)
        h=-u*u.log()-(1-u)*(1-u).log();den1=1-2*gam*block;den2=1-2*gam*(1-block)
        ktest=b*(1-4*gam*block)-2*block*lam
        assert ktest>0
        # Original expression for the optimized exponential tilt (no 1/u division).
        penalty=-b*b*(1-4*gam*block)/4+block*b*lam-block*(den1*den2).log()/2
        base=-J+h-block*p+penalty
        max1=base+rho*(e*u-rho/2)
        shift=(e+rho-b)*(u/(1-u)).sqrt()
        cdf_integral=F(3+shift)-F(shift)
        assert cdf_integral>A('.38')
        gain=Kfac*cdf_integral*2*(l*(1-u)).sqrt()*(1-u)
        max2=base+e**2*u**2/2-(gain if take_mismatch else 0)
        upper.append(max1.upper().max(max2.upper()))
    return max(upper,key=float)
after,before=run(True),run(False);assert after<0<before
print('upper with exact integral',after,'suppressed integral FAIL',before)
