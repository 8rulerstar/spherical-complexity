from sixth import *
def fourth(t,x):
 R=x*x;m=iv.phi(t)/iv.Phi(t);u=t+m;r=m*u;v=1-r
 k=m*(u.sqr()-v);l=m*(3*u+m-u**3-4*m*u.sqr()-m.sqr()*u);z=R*r
 A=-IV(7)/12+2*z-1.5*z.sqr()-2*(x**3)*k/3+R.sqr()*(l-3*k.sqr()/v)/12
 A+=R**3*(k.sqr()/(2*v)-r*l/2+k.sqr()/6+x*k*l/3)
 A+=R**4*(l.sqr()/24+l*r.sqr()/4+r**4/4-r.sqr()*k.sqr()/(4*v))
 H=x-R*m
 b20=k*H*H/2+R*(r*r-m*(m*v-u*r))*H+R*R*(t*m*m-t*t*m*r+2*m*m*m*r)/2
 opt=(-x*v+R*r*x-b20)/v
 return A+r*v*(opt+x/2).sqr()+(1-R)*((u+2*R*m-4*r*x).sqr()/4)
if __name__=='__main__':
 t=np.linspace(1,2.5,20);x=np.linspace(1,.3,20)
 rows=np.stack((t,t,x,x,t*0,t*0),axis=1)
 print(expand(rows,'crit',4)[0].mid()-fourth(IV(t),IV(x)).mid())
