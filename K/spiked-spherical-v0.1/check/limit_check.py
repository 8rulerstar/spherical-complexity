"""Section 3: Psi reduced in (t,delta,theta) equals Ros et al. (13),(14) as rational functions, for symbolic p.
X stands for q^(p-1) and is treated as independent of q, so the identity holds for every p."""
import sympy as sp
q,m,S,E,t,dl,th,X,P=sp.symbols('q m S E t delta theta X p')
def pieces(p,X=None):
    if X is None: x1=lambda s:p*s**(p-1); x2=lambda s:p*(p-1)*s**(p-2); a,b=x1(q),x2(q)
    else: x1=x2=None; a,b=p*X,p*(p-1)*X/q
    k=p-a; dS=p*S/m; mu=p*(E-S)+p*S; c=1/k-th**2/(1-q)
    quad=k/(2*(1-q))*(c*(q-m*m)+2*th*(t-m*dl))+k*dl**2/2+(-p*c+p*(p-1)*(t+th)**2-b*t**2)/2+dS*dl-mu*(t+th)+sp.Rational(1,2)
    return x1,x2,k,dS,mu,c,quad
if __name__=='__main__':
    quad=pieces(P,X)[-1]; sol=sp.solve([sp.diff(quad,z) for z in (t,dl,th)],[t,dl,th],dict=True); assert len(sol)==1
    p=P; qp=q*X; a=p*S/sp.sqrt(2); e=-E/sp.sqrt(2); d=a/p+e; D=(qp-q*q)*(1-qp)-p*qp*(1-q)**2
    Q=sp.Rational(1,2)*(X/(1-X)+(m*m-q)/(1-q))+a*a/p*((1-qp)*q*q/D+m**-2/(1-X))-2*a*d*qp*q*(1-q)/D+d*d*(qp-q*q-p*qp*(1-q)**2)/D
    print('symbolic p: reduced Psi + Q_Ros (rational parts) =',sp.simplify(sp.together(quad.subs(sol[0])+Q)))
