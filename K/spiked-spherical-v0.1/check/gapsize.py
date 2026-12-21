"""Annealed exponent minus replica value at small m, pure p, 40 digits. Uses eq (a),(b) of the paper by iteration."""
from mpmath import mp,mpf,log,sqrt,matrix,det
mp.dps=40
def gap(p,m,r,E):
    m,r,E=map(mpf,(m,r,E)); S,S1=r*m**p,p*r*m**(p-1); mu=p*(E-S)+m*S1
    x1=lambda s:p*s**(p-1); x2=lambda s:p*(p-1)*s**(p-2); x3=lambda s:p*(p-1)*(p-2)*s**(p-3)
    q=m*m; t=-r*m**p
    for _ in range(3000):
        ka=x1(1)-x1(q); th=(1-q)*(mu-(x2(1)-x2(q))*t)/(p*p-p*x1(q)); al=p*th; t=-(S1*m+al*x1(q)+(1-q)*x2(q)*t)/ka; D=(S1**2+x1(q))/ka**2
        q=m*m+al**2*x1(q)+2*al*(1-q)*x2(q)*t+(1-q)**2*(x3(q)*t*t+x2(q)*D)
    h=th/(1-q); T0=t+h*q; T=T0+th; de=-S1/ka+h*m; DD=D+2*h*t+h*h*q; P=DD-(1/ka-th*th/(1-q))
    R=matrix([[1-q,th],[th,P-DD]]); N=matrix([[q-m*m,T0-m*de],[T0-m*de,DD-de*de]]); X=R**-1*N
    psi=log(abs(det(R)))/2+(X[0,0]+X[1,1])/2+(x1(1)*P+x2(1)*T*T)/2-(x1(q)*DD+x2(q)*T0**2)/2+S1*de-mu*T+log(x2(mpf(1)))/2+1
    ann=log(x2(mpf(1))*(1-m*m)*mp.e/p)/2-((E-S)**2+S1**2*(1-m*m)/p)/2
    pin=ann-m**(2*p)*(E-S-(1-m*m)*S1/m)**2/(2*(1-m**(2*p)-p*m**(2*p-2)*(1-m*m)))
    return mp.nstr(ann-psi,4),mp.nstr(pin-psi,4)
for a in ((3,'.05','1.5','1.2'),(4,'.2','-1','1.6'),(3,'.1','2','.5'),(3,'-.1','1.5','1.2'),(3,'.5','1.5','.4'),(3,'.5','1.5','.8')): print(a,'annealed-replica, pinned-replica:',gap(*a))
