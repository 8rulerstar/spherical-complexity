# check 3: Lemma par-model (a)-(d) at random (V,t,e); Lemma par-elem (a)-(e) at random points; numbers quoted in rem:c1-parity; c_1.
from lib9 import *
import random
random.seed(33); mp.dps=50
bad=dict(a=0,b=0,c=0,d=0,dK=0,ds=0); worst_ratio=mpf('inf'); best_ratio=0; asy=[]
for it in range(3000):
    V=mpf(10)**random.uniform(-1.5,1.5); w=mpf(random.uniform(0.01,0.99)); t=sqrt(w/V)
    e0=(1-w)/4; e=e0*mpf(random.random())**2; s=t*(1+e)
    if not s<1/sqrt(V): bad['d']+=1; continue
    if abs(Ups(V,t,1/t-V*t,t))>mpf(10)**(-40): bad['a']+=1
    Kp=Kplus(V,t,s); M=Ups(V,t,Kp,s)
    # maximality: compare with a K-grid
    if max(Ups(V,t,Kp*f,s) for f in (0,0.5,0.9,0.99,1.01,1.1,2,5))>M+mpf(10)**(-40): bad['b']+=1
    # derivative formulas by central differences
    K=Kp*mpf(random.uniform(0.1,3)); hh=mpf(10)**(-15)
    lamV=1/t+V*t; P=K*K+K*(2*V*s-lamV)+V*(s-t)*(V*s-1/t)
    dK=(Ups(V,t,K+hh,s)-Ups(V,t,K-hh,s))/(2*hh)
    if abs(dK+P/(2*V*(V*s+K)))>mpf(10)**(-20)*(1+abs(dK)): bad['dK']+=1
    ds=(Ups(V,t,K,s+hh)-Ups(V,t,K,s-hh))/(2*hh)
    if abs(ds-K*(1-s*(V*s+K))/(2*s*(V*s+K)))>mpf(10)**(-20)*(1+abs(ds)): bad['ds']+=1
    if e>0:
        K1=1/s-V*s
        if not (0<K1<Kp<lamV): bad['c']+=1
        bound=-mpf(49)/3200*(1-w)**2*e*e
        if M>bound: bad['d']+=1
        r=M/bound; worst_ratio=min(worst_ratio,r); best_ratio=max(best_ratio,r)
        if e<mpf('1e-3'): asy.append(M/(-(1-w)/4*e*e))
print("par-model violations",bad,"ratio M/bound in [",float(worst_ratio),",",float(best_ratio),"]  (>=1 means the bound holds)")
print("asymptotic M/(-(1-w)/4 e^2) for e<1e-3: min,max",float(min(asy)),float(max(asy)))

# par-elem at random points with real data
badE=dict(a=0,b=0,c=0,d=0,e=0,f=0,iii=0); n=0
for (a,rho,b) in [(4,'0.5',161),(4,'0.2',641),(6,'0.8',641),(6,'0.5',2561)]:
    for d in find_points(a,rho,b,2):
        for _ in range(150):
            if random.random()<0.5: sg=mpf(10)**random.uniform(-12,0)*mpf('0.999')
            else: sg=1-mpf(random.random())**2
            if not 0<sg<1: continue
            P=parts(d,sg); x=P['x']; n+=1; tol=mpf(10)**(-35)
            if not (0<P['rh']<=x**(a-1)): badE['a']+=1
            if not (-tol*d.p**b<=P['Wg']<=min(d.rho*d.p**b,3*pi**2/16*d.rho*b*d.p**b*sg)*(1+tol)): badE['b']+=1
            if not (sg*(1-tol)<=P['D2']<=2*(a-1)*sg): badE['c']+=1
            if not (2*d.Hg/sg*(1-2*b*sg)<=P['mg']<=2*d.Hg/sg): badE['d']+=1
            if not (x**b/(1-x**b)>=2/(b*sg)*(1-2*b*sg)): badE['d']+=1
            if not (a*d.Ha/2*(1-(a-1)*sg)<=P['ma']<=a*d.Ha/2): badE['e']+=1
            lhs=log(sg/(1-x**(2*a-2)))/2+d.uo**2*x**a/(1+x**a)-sg*P['ma']**2/(2*P['Wa'])
            if abs(lhs-Qa(d,x))>mpf(10)**(-30)*(1+abs(lhs)): badE['f']+=1
            if 2*b*sg+2*d.gam<=mpf(1)/2:
                if not (1-P['rh']**2>=((a-1)*sg+4*d.gam)*(1-2*b*sg-2*d.gam)): badE['iii']+=1
print("par-elem points",n,"violations",badE)

# numbers of rem:c1-parity: a=4, rho=0.6, eps*sqrt(b)=0.45
mp.dps=160
for b in (641,2561,10241,40961):
    d=Data(4,'0.6',b,1-mpf('0.45')/sqrt(b))
    f=lambda y: -L1_closed(d,mp.e**y)
    y0=log(4*d.Hg/(d.p*Kplus(d.V,d.t,d.that)))
    best=max(L1_closed(d,mp.e**(y0+mpf(k)/200)) for k in range(-200,201))
    print("b",b,"T",float(d.T),"n",float(d.n),"max L1 near band",float(best),"b^2*max",float(b*b*best))
# c_1 for a=4 and E_0(4), u_th(4)
a=4; ua=mpf('0.1954781652064919'); w=3*ua; E0=(1+w)/sqrt(a*ua); uth=sqrt(2*mpf(a-1)/(a-2)*log(a-1))
r0=min(mpf(1)/2,9/(64*uth**2)); g0=(r0**a-r0**(2*a-2))/(1-r0**(2*a-2)+(a-1)*r0**(a-2)*(1-r0**2))
print("E0(4)",float(E0),"u_th(4)",float(uth),"c(4,E0)",float(min(mpf(1)/4,(uth**2-E0**2)*g0)))
