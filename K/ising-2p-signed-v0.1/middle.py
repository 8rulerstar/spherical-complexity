from contact import prop
from backend import *
def F(t,x,q,Y,kind,pcap,pk,inv):
 R=x*x;m=t.phi()/t.Phi();u=t+m;z=(1+R*u*m if kind=="crit" else x*u if kind=="axis" else 0)
 res=-2*t.Phi().log();C=0
 for i,s in enumerate([1,-1]):
  a=q*s;w=(1+a)/2;corr=a*(1-(1-R)*(1-pcap))
  y=t._lift(Y[i]);P=Jet.Phi2(y,y,corr)
  b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/P
  C+=w*(s-q)*b
  res+=w*(P.log()-(1+a).log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)
 return res+(1-R)*(1-pcap)*C*C/(1-q*q)+.5*(q*z+2*x*C).sqr()/(1+q*q)+(1-R)*pk*(q*(R*m+(u-2*R*m)*inv)+C).sqr()
def test(rows,kind):
 a,b,c,d,l,h,i,k=rows.T
 xs=[IV(a,b),IV(c,d),IV(l,h)]
 # Group n in [i,k]. Freeze n, q^(n-2) and n*q^(n-2)/(1+q^n) at target.
 if i.min()==257:
  P=IV(0,(IV(h)**255).hi)
  pk=IV(0,(257*P).hi)
  inv=IV(0,(IV(1)/257).hi)
 else:
  P=iv.exp(IV(i-2,k-2)*iv.log(xs[2]))
  pk=IV(i,k)*P/(1+P*xs[2].sqr())
  # n q^(n-2) <= i q^(i-2) when q<=i/(i+1), otherwise <= 1/(e q² (-log q))
  other=1/(iv.exp(IV(1))*IV(l).sqr()*(-iv.log(IV(h))))
  alt=IV(np.where((IV(h)*(IV(i)+1)).hi<=i,(IV(i)*IV(P.hi)).hi,other.hi))
  pk=IV(pk.lo,np.minimum(pk.hi,(alt/(1+P*xs[2].sqr())).hi))
  inv=1/IV(i,k)
 assert np.all(P.lo<=P.hi) and np.all(pk.lo<=pk.hi) and np.all(inv.lo<=inv.hi)
 if negative:
  P=-P;pk=IV(0)
 t,x,q=mid=[v.mid() for v in xs];m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t)
 Y=prop(t,x,q,1+x*x*(t+m)*m if kind=='crit' else x*(t+m) if kind=='axis' else 0)
 def run(xx,n):return F(*[Jet.var(j,v,3,n) for j,v in enumerate(xx)],Y,kind,P,pk,inv)
 center=run([IV(v) for v in mid],1);full=run(xs,2)
 ub=center.c[0];dx=[v-y for v,y in zip(xs,mid)]
 scores=[]
 for j in range(3):
  z=center.c[j+1]*dx[j];ub+=z;scores.append(z.abs().hi)
  for o in range(j+1):
   v=[0]*3;v[j]+=1;v[o]+=1
   z=full.coef(v)*(dx[j]*dx[o] if o!=j else dx[j].sqr());ub+=z
   scores[j]+=z.abs().hi;scores[o]+=z.abs().hi
 scores.append(np.where(i<k,center.c[0].width()*np.minimum(1,(k-i)/(1+i*(h-l)*i)), -1))
 scores=np.array(scores)
 alt_scores=np.array([b-a,2*(d-c),4*(h-l),np.minimum(.25,(k-i)/i)])
 scores=np.where(np.isfinite(scores).all(axis=0),scores,alt_scores)
 return np.isfinite(ub.hi)&(ub.hi<0)&(pk.lo<=pk.hi),np.argmax(scores,axis=0)
def main(kind,lo,hi):
 T=np.linspace(.46875,1,10) if kind=='axis' else np.linspace(1,2.5,25) if kind=='crit' else np.linspace(.46875,2.5,27)
 X=np.linspace(.25,1,13); Q=np.linspace(.125,31/32,28)
 rows=np.array([[a,b,c,d,l,h,lo,hi] for a,b in zip(T,T[1:]) for c,d in zip(X,X[1:]) for l,h in zip(Q,Q[1:])])
 start=time.time();count=out=0
 for dep in range(40):
  a,b,c,d,l,h,i,k=rows.T;t=IV(a,b);R=IV(c,d).sqr();m=iv.phi(t)/iv.Phi(t);u=t+m
  skip=(u.hi<1)|(R.hi<(2/(IV(i,k)+2)).lo)|((u-(1-R)*IV(i-2,k-2)*m).hi<=0)|((u.sqr()*(R+2*(1-R)/IV(i,k))).hi<1)
  skip|=(u.hi<(1/iv.sqrt(R+2*(1-R)/IV(i,k))+.5*(1-R)*IV(i-2,k-2).sqr()/IV(i,k)*m).lo)
  if lo==hi and lo in (5,7):
   skip|=(iv.sqrt(R)*(u-(lo-2)*(1-R)*m)-1-R*m*u).lo>0
  if lo==257:skip[:]=False
  out+=int(skip.sum());rows=rows[~skip]
  if not len(rows):print(dep,count,out,0);print('PASS');return
  rest=[]
  for chunk in np.array_split(rows,math.ceil(len(rows)/4096)):
   ok,j=test(chunk,kind);count+=int(ok.sum());z=chunk[~ok];s=2*j[~ok];ar=np.arange(len(s))
   aa=z.copy();bb=z.copy();mid=np.where(s==6,np.sqrt(z[:,6]*z[:,7]),(z[ar,s]+z[ar,s+1])/2)
   aa[ar,s+1]=np.where(s==6,(np.floor((mid-1)/2)*2+1),mid);bb[ar,s]=np.where(s==6,(np.floor((mid-1)/2)*2+1)+2,mid)
   assert np.all((s!=6)|((aa[:,7]+2==bb[:,6])&(aa[:,7]%2==1)&(bb[:,6]%2==1)))
   assert np.all(aa[:,7]>=aa[:,6]) and np.all(bb[:,7]>=bb[:,6])
   rest.extend([aa,bb])
  rows=np.concatenate(rest)
  print(dep,count,out,len(rows),round(time.time()-start,1),flush=True)
  if not len(rows):print('PASS');return
  if len(rows)>15000:break
 print(rows[:2]);raise SystemExit(1)
if __name__=='__main__':
 negative=sys.argv[4]=='-'
 lo,hi=map(int,sys.argv[2:4])
 assert (lo,hi) in [(5,5),(7,7),(9,255),(257,257)] and sys.argv[4] in ['+','-']
 main(sys.argv[1],lo,hi)
