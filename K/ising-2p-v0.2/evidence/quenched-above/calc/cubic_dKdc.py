# Symbolic dK/dc at c=1 (implicit differentiation in the tau-chart of cubic_coef.py), then numeric check.  [계산 + 수치만]
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import sympy as sp, mpmath as mp
t,eps,p=sp.symbols('tau epsilon p',real=True)
S=sp.Function('s')(t)
c=1-eps
A=c+eps*p/2; S0=sp.sqrt(A); u=t+S; R=S0*u
rhs=c*eps*S*(p-2)/S0
y2=(2*c*R-p*rhs)/(4*A); yp=(2*rhs+2*eps*R)/(4*A)
e=y2+yp; hb=2*y2/sp.sqrt(c); Vy=1-(c/A)*S*u
D=hb+Vy-2
sub_ds={sp.Derivative(S,t):-S*(t+S)}
def dt(x): return sp.diff(x,t).subs(sub_ds)
Dt=dt(D); et=dt(e)
K=(Dt/et)**3/(6*Vy**3)
# dK/deps at eps=0 along D=0:  K_eps + K_tau * tau'(eps),  tau' = -D_eps/D_tau
Ke=sp.diff(K,eps).subs(sub_ds); Kt=dt(K); De=sp.diff(D,eps).subs(sub_ds)
dK=(Ke - Kt*De/Dt).subs(eps,0)
sym,val=sp.symbols('s_c t_c')
dK=dK.subs(S,sym).subs(t,val)
dK=sp.simplify(dK)
# polynomial in p?
dKdc=-dK   # c = 1-eps
P=sp.Poly(sp.together(dKdc).as_numer_denom()[0],p); Q=sp.Poly(sp.together(dKdc).as_numer_denom()[1],p)
print("numerator degree in p:",P.degree()," denominator degree in p:",Q.degree())
# numeric: tau_c from SK: D=2e+V-2 with e=u/2 -> tau+s+1-s(tau+s)-2=0
mp.mp.dps=40
sf=lambda x: mp.npdf(x)/mp.ncdf(x)
tc=mp.findroot(lambda x: x+sf(x)+1-sf(x)*(x+sf(x))-2, 1.09)
sc=sf(tc)
f=sp.lambdify((p,sym,val),dKdc,'mpmath')
for pp in (3,4,5,6,8):
    print("p=%d dK/dc|_{c=1} (symbolic, at tau_c=%s) = %s"%(pp,mp.nstr(tc,20),mp.nstr(f(pp,sc,tc),20)))
# coefficients a0+a1 p+a2 p^2 (if polynomial)
coef=sp.Poly(sp.simplify(sp.together(dKdc)*Q.as_expr()),p)
if Q.degree()==0:
    cs=[sp.lambdify((sym,val),sp.simplify(cf/Q.as_expr()),'mpmath')(sc,tc) for cf in sp.Poly(sp.together(dKdc).as_numer_denom()[0],p).all_coeffs()]
    print("dK/dc|_{c=1} = polynomial in p, coefficients (highest first):",[mp.nstr(x,20) for x in cs])
