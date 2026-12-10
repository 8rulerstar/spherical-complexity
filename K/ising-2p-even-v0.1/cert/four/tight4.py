from backend import *
from scan import calc
def F(t,R,q,Y=None):
 m=t.phi()/t.Phi();u=t+m;r=m*u;v=1-r;j=u-2*(1-R)*m
 if Y is None:
  h=R*j/(1+R*r);H=h-R*m;k=m*(u*u-v)
  b20=k*H*H/2+R*(r*r-m*(m*v-u*r))*H+R*R*(t*m*m-t*t*m*r+2*m*m*m*r)/2
  F2=(-h*v+R*r*h-b20)/v
 res=-2*t.Phi().log(); C=0
 for i,s in enumerate([1,-1]):
  a=s*q;w=(1+a)/2;corr=a*(1-(1-R)*(1-q*q))
  y=t+a*H+q*q*F2 if Y is None else q._lift(Y[i])
  P=Jet.Phi2(y,y,corr); b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/P
  C=C+w*(s-q)*b
  res+=w*(P.log()-(1+a).log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)
 return res+(1-R)*C*C+R/2*(q*j+2*C).sqr()/(1+q*q)+(1-R)/4*q*q*(q*(j+2*m)+4*C).sqr()/(1+(q*q).sqr())
def test(box,near):
 a,b,c,d,l,h=box.T;t=IV(a,b);R=IV(c,d);q=IV(l,h)
 m=iv.phi(t)/iv.Phi(t);u=t+m;r=m*u;j=u-2*(1-R)*m
 D=iv.sqrt(R)*j-1-R*r
 skip=(D.lo>0)|((u.sqr()*(1+R)/2).hi<1)
 if near:
  A2=(1-R*r)*D*(iv.sqrt(R)*j+1+R*r)/(2*(1+R*r))
  w=F(Jet.const(t,1,4),Jet.const(R,1,4),Jet.var(0,q,1,4)).c[4]
  return skip,np.minimum(0,A2.hi)+(IV(np.maximum(0,w.hi))*IV(1/64)).hi,w.hi,A2.hi
 xs=[t,R,q]; mid=[x.mid() for x in xs]
 Y=calc(mid[0],mid[1],4,mid[2])[0]
 def run(xx,n):return F(*[Jet.var(i,x,3,n) for i,x in enumerate(xx)],Y)
 center=run([IV(x) for x in mid],1);full=run(xs,2)
 ub=center.c[0];dx=[x-y for x,y in zip(xs,mid)]
 scores=[]
 for i in range(3):
  z=center.c[i+1]*dx[i];ub+=z;scores.append(z.abs().hi)
  for k in range(i+1):
   v=[0]*3;v[i]+=1;v[k]+=1
   z=full.coef(v)*(dx[i]*dx[k] if k!=i else dx[i].sqr());ub+=z
   scores[i]+=z.abs().hi;scores[k]+=z.abs().hi
 return skip,ub.hi,np.argmax(scores,axis=0),None
def main(near):
 grid=[np.linspace(.46875,1.875,31),np.linspace(.390625,1,17),np.linspace(0,.125,17) if near else np.linspace(.125,63/64,40)]

 boxes=np.array([x.flatten() for x in np.meshgrid(*[v[:-1] for v in grid])]).T
 boxes=np.stack([boxes,boxes+np.array([np.diff(v).max() for v in grid])],axis=2).reshape(-1,6)
 for i,v in enumerate(grid):
  boxes[:,2*i+1]=v[np.searchsorted(v,boxes[:,2*i])+1]
 count=out=0;start=time.time()
 for depth in range(32):
  rest=[]
  for chunk in np.array_split(boxes,math.ceil(len(boxes)/4096)):
   skip,ub,w,A=test(chunk,near)
   ok=np.isfinite(ub)&(ub<0)
   if near:ok=np.isfinite(w)&np.isfinite(A)&(w<(IV(np.where(chunk[:,5]<=.0625,-.015625,.21875))-32*IV(np.minimum(A,0))).lo)
   count+=int((ok&~skip).sum());out+=int(skip.sum())
   idx=~(ok|skip);z=chunk[idx]
   if near:
    k=np.argmax((z[:,1::2]-z[:,::2])*[1,2,1],axis=1)
   else:k=w[idx]
   ar=np.arange(len(z));i=2*k
   aa=z.copy();bb=z.copy();aa[ar,i+1]=bb[ar,i]=(z[ar,i]+z[ar,i+1])/2
   rest.extend([aa,bb])
  boxes=np.concatenate(rest)
  print(depth,count,out,len(boxes),round(time.time()-start,1),flush=True)
  if not len(boxes):print('PASS');return
  if len(boxes)>120000:break
 print(boxes[:3]);raise SystemExit(1)
if __name__=='__main__':main(sys.argv[1]=='near')
