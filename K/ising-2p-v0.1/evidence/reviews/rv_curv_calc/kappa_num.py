import random, math
mx=0
for _ in range(20000):
    c=random.uniform(0.01,0.99); p=random.choice([3,4,5,6,8])
    A=c+(1-c)*p/2; B=c+(1-c)*p*(p-1)/2
    mu=random.uniform(0.01,0.99)        # m*u in (0,1), V=1-mu
    R=random.uniform(-3,3); Y=random.uniform(-3,3)
    V=1-mu; a=A+c; k=mu/(V*A); Jpp=-k*A
    gam=R+c*Y
    Fqq=-1+2*Jpp*R**2/A+c**2*mu**2/A**2-2*gam**2/a+c*Y**2
    beta=k*R+gam/a
    psi2=Fqq+(2*beta)**2/(2/a+2*k)
    eps=c*mu/A; Vy=1-eps; yb=math.sqrt(c)*Y
    kap=Vy*(yb+2-Vy)/(2-Vy); D=yb+Vy-2
    mx=max(mx,abs(psi2-kap*D)/(1+abs(psi2)))
print('max rel diff',mx)
