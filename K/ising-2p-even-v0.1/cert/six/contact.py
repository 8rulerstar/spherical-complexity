from backend import *
def prop(t,x,q,z):
 m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t);u=t+m;R=x*x
 s=np.array([[1.],[-1.]])
 a=q*s;w=(1+a)/2;r=a*R;g=np.sqrt((1-r)/(1+r))
 y=t+a*(x*z/(1+R*u*m)-R*m)
 K=(1-R)/(1-q*q)+2*R/(1+q*q)
 for _ in range(10):
  P=np.maximum(ndtr(y)-2*owens_t(y,g),1e-100)
  ph=np.exp(-y*y/2)/np.sqrt(2*np.pi)
  b=ph*ndtr(g*y)/P
  db=-y*b+ph*g*np.exp(-.5*(g*y)**2)/np.sqrt(2*np.pi)/P-2*b*b
  C=((s-q)*w*b).sum(axis=0)
  L=K*C+x*q*z/(1+q*q)
  f=y+(1+r)*b-u-(s-q)*L
  def J(i,j):return (1+(1+r[i])*db[i] if i==j else 0)-(s[i]-q)*K*(s[j]-q)*w[j]*db[j]
  A,B,E,D=J(0,0),J(0,1),J(1,0),J(1,1)
  y-=np.clip(np.array([D*f[0]-B*f[1],A*f[1]-E*f[0]])/(A*D-B*E),-.5,.5)
 return y
