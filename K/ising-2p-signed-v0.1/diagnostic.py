"""Independent Decimal diagnostic. No interval guarantees. Python 3 standard library."""
from decimal import Decimal as D,getcontext
getcontext().prec=85
pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628')
s=(2*pi).sqrt()
def phi(t):return (-t*t/2).exp()/s
def Phi(t):
 term=t;v=t
 for n in range(1,160):
  term*=-t*t/(2*n)
  v+=term/(2*n+1)
  if abs(term)<D('1e-84'):break
 return D('.5')+v/s
def diag(y,a):
 # Mehler expansion integrated over the two half-lines.
 b,c=D(1),y;w=a;tot=a
 for n in range(2,155):
  w*=a/n;tot+=w*c*c
  b,c=c,y*c-(n-1)*b
 return Phi(y)**2+phi(y)**2*tot
def data(t):
 m=phi(t)/Phi(t);u=t+m;r=m*u;j=u-(1-R)*(p-2)*m
 return m,u,r,j,x*j-1-R*r
def test(t,q):
 m,u,r,j,d=data(t);z=x*j
 h=x*z/(1+R*r);H=h-R*m;P=q**(p-2)
 C=0;f=0
 for sign in (-1,1):
  a=sign*q*(R+(1-R)*P);w=(1+sign*q)/2
  y=t+sign*q*H-x*q*q/2
  L=diag(y,a);b=phi(y)*Phi(y*((1-a)/(1+a)).sqrt())/L
  f+=w*((L/(2*w*Phi(t)**2)).ln()+2*b*(t-y)-(b-m)**2-a*b*b)
  C+=w*(sign-q)*b
 f+=(1-R)*(1-P)*C*C/(1-q*q)
 for k,S,weight in [(2,j,R),(p,j+(p-2)*m,1-R)]:
  Z=-q**(k-1)*(q*S+k*C)/(1+q**k)
  f+=weight/k*(Z*Z+q**(k-2)*(q*(S+Z)+k*C)**2)
 # Compare the raw signed Gaussian completion with the relabeled expression.
 Q=abs(q); side=1 if q>0 else -1
 cc=side*C
 last=(1-R)*P*(Q*(j+(p-2)*m)+p*cc)**2/(p*(1+P*Q*Q))
 if side<0:assert last<=0
 assert abs((Z*Z+P*(q*(S+Z)+p*C)**2)*(1-R)/p-last)<D('1e-73')
 a2=(1-R*r)*d*(z+1+R*r)/(2*(1+R*r))
 return f/q**4,(f-a2*q*q)/q**4
count=0
for p in [5,7,9,15,31,255,257,513]:
 for frac in [(1,2),(50,89),(19,32),(9,10),(61,64),(31,32),(999999,1000000)]:
  c=D(frac[0])/frac[1];A=c+p*(1-c)/2;R=c/A;x=R.sqrt()
  l=D(1);h=D(5)
  if data(h)[-1]<=0:continue
  assert data(l)[-1]<0<data(h)[-1]
  for _ in range(205):
   t=(l+h)/2
   if data(t)[-1]>0:h=t
   else:l=t
  values=[]
  for dt in ['0','1e-24','1e-12','1e-6']:
   for n in [3,8,16,24,32,40]:
    for side in (-1,1):
     q=side*D(2)**(-n);v,w=test(l-D(dt),q);values.append((v,w));count+=1
     assert v<0 and w<0,(p,c,dt,q,v,w)
  print(p,frac,'critical t',str(l)[:18],'max F/q^4',float(max(v for v,w in values)),'max residual/q^4',float(max(w for v,w in values)))
print('PASS diagnostic',count)
