from backend import *
def bound(rows,kind):
 a,b,c,d,l,h=rows.T
 T=IV(a,b); x=IV(c,d); R=x*x; Q=IV(l,h)
 m=iv.phi(T)/iv.Phi(T);u=T+m;r=m*u;v=1-r
 skip=(u.hi<1)|((x*u).hi<.707)
 if kind=='crit':
  z=1+R*r;skip|=((x*u-z).hi<0)
 elif kind=='axis':
  z=x*u;skip|=((x*u-1-R*r).lo>0)
 else:z=IV(0)
 H0=x*z/(1+R*r); H=H0-R*m
 k=m*(u*u-v)
 b20=k*H*H/2+R*(r*r-m*(m*v-u*r))*H+R*R*(T*m*m-T*T*m*r+2*m*m*m*r)/2
 F2=(-H0*v+R*r*H0-b20)/v
 q=Jet.var(0,Q,1,4); t=Jet.const(T,1,4)
 P=q.sqr().sqr()
 C=0;res=0
 for s in [1,-1]:
  A=q*s;w=(1+A)/2;corr=A*(R+(1-R)*P)
  y=t+A*H+q*q*F2
  p=Jet.Phi2(y,y,corr); b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/p
  C=C+w*(s-q)*b
  res+=w*(p.log()-(1+A).log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)
 # Bound large p cost separately after Taylor expansion.
 V=res+(1-R)*(1+q*q)*C*C+.5*(q*z+2*x*C).sqr()/(1+q*q)+(1-R)*P/6*(q*(u+4*R*m)+6*C).sqr()/(1+P*q*q)
 w=V.c[4];A2=(1-R*r)*(z.sqr()-(1+R*r).sqr())/(2*(1+R*r))
 if kind=='crit':A2=IV(0)
 # |C| bounded over every box; high-order cost <= (2.5 q^4 +16 q^2 C^2) q^4.
 return skip,w.hi,A2.hi,C.c[0].abs().hi
def main(kind):
 grid=[np.linspace(.46875,2.5,33),np.linspace(.5,1,17),np.linspace(0,.125,9)]
 boxes=np.array([[a,b,c,d,l,h] for a,b in zip(grid[0],grid[0][1:]) for c,d in zip(grid[1],grid[1][1:]) for l,h in zip(grid[2],grid[2][1:])])
 count=out=0;start=time.time()
 for depth in range(32):
  rest=[]
  for chunk in np.array_split(boxes,math.ceil(len(boxes)/4096)):
   skip,w,A,C=bound(chunk,kind)
   ok=(C<.3125)&np.isfinite(w)&np.isfinite(A)&(w<(-.0009765625-32*IV(np.minimum(A,0))).lo)
   count+=int((ok&~skip).sum());out+=int(skip.sum())
   z=chunk[~(ok|skip)]
   k=np.argmax((z[:,1::2]-z[:,::2])*[1,2,4],axis=1)
   ar=np.arange(len(z));i=2*k
   aa=z.copy();bb=z.copy();aa[ar,i+1]=bb[ar,i]=(z[ar,i]+z[ar,i+1])/2
   rest.extend([aa,bb])
  boxes=np.concatenate(rest)
  print(kind,depth,count,out,len(boxes),round(time.time()-start,1),flush=True)
  if not len(boxes):print('PASS');return
  if len(boxes)>100000:break
 print(boxes[:3]);raise SystemExit(1)
if __name__=='__main__':main(sys.argv[1])
