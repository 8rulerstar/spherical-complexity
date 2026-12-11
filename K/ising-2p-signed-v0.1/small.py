from backend import *
def bound(rows,kind):
 a,b,c,d,l,h=rows.T
 T=IV(a,b); x=IV(c,d); R=x*x; Q=IV(l,h)
 m=iv.phi(T)/iv.Phi(T);u=T+m;r=m*u;v=1-r
 z=1+R*r if kind=='crit' else x*u if kind=='axis' else IV(0)
 H=x*z/(1+R*r)-R*m
 F2=-x/2 if kind=="crit" else 0
 order=6 if kind=="crit" else 4; q=Jet.var(0,Q,1,order); t=Jet.const(T,1,order)
 lam=IV(-.125,.125) if n==5 else IV(-1/512,1/512); P=q*q*lam
 C=0;res=0
 for s in [1,-1]:
  A=q*s;w=(1+A)/2;corr=A*(R+(1-R)*P)
  y=t+A*H+q*q*F2
  p=Jet.Phi2(y,y,corr); b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/p
  C=C+w*(s-q)*b
  res+=w*(p.log()-(1+A).log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)

 V=res+(1-R)*(1-P)*C*C/(1-q*q)+.5*(q*z+2*x*C).sqr()/(1+q*q)
 cap=IV(.125 if n==5 else 1/512)
 V+=(1-R)*q*q*cap/n*(q*(u+(n-2)*R*m)+n*C).sqr()
 skip=(u.hi<1)|(R.hi<(IV(2)/(n+2)).lo)|((x*(u-(n-2)*(1-R)*m)-1-R*r).lo>0)
 if kind=="crit":
  from compact6 import fourth
  w=fourth(T,x)+(1-R)*cap/n*(u+(n-2)*R*m-n*r*x).sqr()+IV(np.maximum(0,V.c[6].hi))/64
  return skip,w.hi,np.zeros_like(a),C.c[0].abs().hi
 w=V.c[4];A2=(1-R*r)*(z.sqr()-(1+R*r).sqr())/(2*(1+R*r))
 if kind=='crit':A2=IV(0)

 return skip,w.hi,A2.hi,C.c[0].abs().hi
def main(kind):
 grid=[np.linspace(1 if kind=="crit" else .46875,1 if kind=="axis" else 2.5,33),np.linspace(.4375,1,19),np.linspace(0,.125,9)]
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
if __name__=='__main__':
 n=int(sys.argv[2]);assert n in (5,7)
 main(sys.argv[1])
