import math
def Phi(x): return 0.5*math.erfc(-x/math.sqrt(2))
def phi(x): return math.exp(-x*x/2)/math.sqrt(2*math.pi)
def ell(x1,x2,r):  # log Phi_2 to O(r^3) via tetrachoric series (He_0, He_1, He_2)
    P=Phi(x1)*Phi(x2)+r*phi(x1)*phi(x2)+r*r/2*x1*x2*phi(x1)*phi(x2)+r**3/6*(x1*x1-1)*(x2*x2-1)*phi(x1)*phi(x2)
    return math.log(P)
def L(m1,m2,v1,v2,r):
    d=1-r*r
    return 0.5*(m1*m1-2*r*m1*m2+m2*m2)/d+ell(v1+m1,v2+m2,r)
def j(v1,v2,r):
    # Newton with numerical derivatives
    m=[-0.5,-0.5]; h=1e-5
    for it in range(60):
        f=lambda a,b:L(a,b,v1,v2,r)
        g=[(f(m[0]+h,m[1])-f(m[0]-h,m[1]))/(2*h),(f(m[0],m[1]+h)-f(m[0],m[1]-h))/(2*h)]
        H11=(f(m[0]+h,m[1])-2*f(*m)+f(m[0]-h,m[1]))/h**2
        H22=(f(m[0],m[1]+h)-2*f(*m)+f(m[0],m[1]-h))/h**2
        H12=(f(m[0]+h,m[1]+h)-f(m[0]+h,m[1]-h)-f(m[0]-h,m[1]+h)+f(m[0]-h,m[1]-h))/(4*h*h)
        det=H11*H22-H12**2
        d0=( H22*g[0]-H12*g[1])/det; d1=(-H12*g[0]+H11*g[1])/det
        m=[m[0]-d0,m[1]-d1]
        if abs(d0)+abs(d1)<1e-13: break
    return L(m[0],m[1],v1,v2,r)
def tau_of(v):
    t=v
    for _ in range(200):
        s=phi(t)/Phi(t); g=t+s-v; dg=1-s*(t+s)
        t-=g/dg
    return t
for v1,v2 in [(0.8,1.3),(1.5,0.6),(2.0,2.0)]:
    hr=2e-3
    fd=(j(v1,v2,hr)-2*j(v1,v2,0)+j(v1,v2,-hr))/hr**2
    t1,t2=tau_of(v1),tau_of(v2); s1,s2=phi(t1)/Phi(t1),phi(t2)/Phi(t2)
    print(v1,v2,'fd',round(fd,6),'formula',round(s1*s2*(t1+s1)*(t2+s2),6),'d_r j fd',(j(v1,v2,hr)-j(v1,v2,-hr))/(2*hr))
