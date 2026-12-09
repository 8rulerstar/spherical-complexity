# closed forms in u_c=2e_c (SK critical point: s_c=1-1/u_c, tau_c=u_c-s_c) of K(1) and dK/dc|_{c=1}.  [계산]
import sys; sys.argv=['x']
exec(open('calc/cubic_dKdc.py').read().split("# numeric:")[0])
U=sp.symbols('u_c',positive=True)
expr=sp.together(dKdc).subs({sym:1-1/U, val:U-1+1/U})
num,den=sp.fraction(sp.together(expr))
Pn=sp.Poly(sp.expand(num),p)
for k,cf in zip(range(Pn.degree(),-1,-1),Pn.all_coeffs()):
    print("p^%d:"%k, sp.factor(sp.simplify(cf/den)))
uc=2*mp.mpf('0.67213297588087786486107979202151978')
ucs=sp.Float("1.34426595176175572972215958404303956",40); print([sp.N((cf/den).subs(U,ucs),25) for cf in Pn.all_coeffs()])
K0=sp.simplify(((Dt/et)**3/(6*Vy**3)).subs(eps,0).subs(S,sym).subs(t,val).subs({sym:1-1/U,val:U-1+1/U}))
print("K(1)=",sp.factor(K0), sp.N(K0.subs(U,ucs),25))
