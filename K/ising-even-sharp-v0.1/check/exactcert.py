from backend import *
if not __debug__:raise SystemExit("Assertions required")
eta=iv.const('0.511240653058')
def trial(t,x,q,mode,Y=None):
 R=x*x;m=t.phi()/t.Phi();u=t+m;r=m*u;v=1-r
 z=[t*0,x*(u-2*(1-R)*m),1+R*r][mode%3]
 if mode==5:z=q._lift(ZFIX)
 H0=x*z/(1+R*r); H=H0-R*m
 if mode==2:H=x-R*m
 T=-x/2 if mode==2 else 0
 C=0;F=-2*t.Phi().log()
 for i,s in enumerate((1,-1)):
  a=s*q;w=(1+a)/2;corr=a*(R+(1-R)*q*q)
  y=t+a*H+q*q*T if Y is None else q._lift(Y[i])
  p=Jet.Phi2(y,y,corr); b=y.phi()*(y*((1-corr)/(1+corr)).sqrt()).Phi()/p
  C=C+w*(s-q)*b
  F+=w*(p.log()-(1+a).log()+2*b*(t-y)-(b-m).sqr()-corr*b*b)
 return F+(1-R)*C*C/(1-q*q)+(q*z+2*x*C).sqr()/2/(1+q*q),C
def params(t,x,mode):
 m=iv.phi(t)/iv.Phi(t);u=t+m;r=m*u;R=x.sqr();d=1-R
 z=[t*0,x*(u-2*(1-R)*m),1+R*r][mode%3]
 skip=(u.hi<1)|((2*d.sqr()*m).lo>(eta*(u-1+2*(1-R.sqr())*m)).hi)
 skip|=R.lo>(iv.const(".49")/(2-iv.const(".49"))).hi
 skip|=(x*u).hi<iv.sqrt(1-eta).lo
 skip|=((1+R)*u.sqr()).hi<2
 if mode in (1,2):
  cut=x*(u-2*(1-R)*m)-1-R*r+(.015625 if NEAR else 0)
  if mode==2:skip|=cut.hi<-.03125
  if mode==1:skip|=(cut.lo>-.03125)&(t.lo>=1)
 if mode==5:z=ZFIX
 return skip,m,r,z
def near(t,x,q,mode):
 R=x.sqr();skip,m,r,z=params(t,x,mode)
 A2=(1-R*r)*(z.sqr()-(1+R*r).sqr())/(2*(1+R*r))
 def run(Q,n):return trial(Jet.const(t,1,n),Jet.const(x,1,n),Jet.var(0,Q,1,n),mode)
 if mode==2:
  F,C=run(q,6); w=fourth(t,x)+(1-R)*R*r*r+IV(np.maximum(0,F.c[6].hi))/64
 else:
  F,C=run(q,4);w=F.c[4]
 pen=eta/(2*(1-eta))*(z+2*x*m+4*x).sqr()
 if mode==1:
  h=x*z/(1+R*r)
  p4=(z+2*x*m+4*x*(-r*h+IV(-.09375,.09375))).abs()
  cap=IV(np.maximum(p4.hi,((z+4*x*m+6*x)/8).hi))
  pen=IV(np.minimum((eta/(2*(1-eta))).hi,((1-R)/(4*R)).hi))*cap.sqr()
  return skip,np.maximum((w+pen+IV(np.minimum(0,A2.hi))*64).hi,C.c[3].abs().hi-6)
 ub=w+pen+IV(np.minimum(0,A2.hi))*64
 if mode==2:
  band=IV(np.where(t.lo<3,.00390625,.015625))
  v=-x*r+IV(-band.hi,band.hi)
  p4=(z+2*x*m+4*x*v).sqr()-4*R*v.sqr()
  prest=(z+4*x*m+6*x)/8
  cap=IV(np.maximum(p4.hi,prest.sqr().hi))
  penalty=IV(np.minimum((eta/(2*(1-eta))).hi,((1-R)/(4*R)).hi))
  ub=w+penalty*cap
  return skip,np.maximum(ub.hi,C.c[3].abs().hi-64*band.hi)
 return skip,np.maximum(ub.hi,C.c[1].abs().hi-1)
def edge(t,x,q):
 R=x.sqr();m=iv.phi(t)/iv.Phi(t);u=t+m
 C=IV(np.maximum((1-eta).lo,(2*R/(1+R)).lo))
 A=C/R
 a=(1-R).sqr()/eta-1
 L=IV(np.where(a.lo>=0,(2*(R+A*a)).lo,0.))
 E2=np.maximum(((1+R*m*u)/(2*iv.sqrt(C))+(iv.sqrt(A)-1/iv.sqrt(A))*m).hi,((1+R*m*u)/(2*iv.sqrt(iv.const(".49")))+(iv.sqrt(iv.const(".49"))/x-x/iv.sqrt(iv.const(".49")))*m).hi)
 U=IV(np.minimum(((u-L*m)/(2*iv.sqrt(A))).hi,E2))
 base=iv.log(2*iv.Phi(t))+m.sqr()/2-m*u/2
 def S(e):return base+iv.sqrt(A)*m*e-e.sqr()
 p=(1-IV(q.lo))/2
 return (U.hi<.5)|(np.minimum(S(IV(.5)).lo,S(U).lo)>(-p*iv.log(p)-(1-p)*iv.log(1-p)).hi)
def cover(mode,nearby):
 global NEAR
 NEAR=nearby
 low,high=[(.46875,8),(.46875,1),(1,8)][mode%3]
 if not nearby:high=6.5
 elif mode==1:high=8
 if mode==3:low=1;mode=0
 if mode==4:low=1;mode=1
 elif mode in (0,1) and not nearby and low<1:high=1
 T=np.linspace(low,high,1+int(np.ceil((high-low)*16)))
 X=np.linspace(0,1,17)
 Q=np.linspace(0,.125,5) if nearby else np.linspace(.125,.984375 if low==1 else .9375,29)
 rows=np.array([[a,b,c,d,l,h] for a,b in zip(T,T[1:]) for c,d in zip(X,X[1:]) for l,h in zip(Q,Q[1:])])
 n=out=0;start=time.time();worst=-np.inf
 for j in range(36):
  rem=[]
  for z in np.array_split(rows,math.ceil(len(rows)/4096)):
   t,x,q=[IV(z[:,i],z[:,i+1]) for i in (0,2,4)]
   skip=params(t,x,mode)[0];out+=skip.sum();z=z[~skip]
   if not len(z):continue
   t,x,q=[IV(z[:,i],z[:,i+1]) for i in (0,2,4)]
   if not nearby:
    drop=edge(t,x,q);out+=drop.sum();z=z[~drop]
    if not len(z):continue
    t,x,q=[IV(z[:,i],z[:,i+1]) for i in (0,2,4)]
   _,u=near(t,x,q,mode) if nearby else mid(t,x,q,mode)
   ok=np.isfinite(u)&(u<0);n+=ok.sum()
   if ok.any():worst=max(worst,u[ok].max())
   zz=z[~ok]
   i=2*np.argmax((zz[:,1::2]-zz[:,::2])*([1,1.5,3] if nearby else [1,1.2,2]),axis=1)
   aa=zz.copy();bb=zz.copy();ar=np.arange(len(i))
   aa[ar,i+1]=bb[ar,i]=(zz[ar,i]+zz[ar,i+1])/2
   rem.extend((aa,bb))
  rows=np.concatenate(rem) if rem else []
  print(mode,nearby,j,n,out,len(rows),worst,round(time.time()-start,1),flush=True)
  if not len(rows):return
  if len(rows)>160000:break
 print(rows[::max(1,len(rows)//5)][:5]);raise SystemExit(1)
def numeric(t,x,q,mode):
 m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t);u=t+m;R=x*x
 z=[0*t,x*(u-2*(1-R)*m),1+R*m*u][mode%3]
 if mode==5:z=ZFIX.mid()
 s=np.array([[1.],[-1.]])
 a=q*s;w=(1+a)/2;r=a*(R+(1-R)*q*q);g=np.sqrt((1-r)/(1+r))
 y=t+a*(x*z/(1+R*u*m)-R*m)
 p4=np.minimum(1-R,2*R*float(eta.mid())/(1-float(eta.mid())))
 if mode==0:p4=p4*0
 K=(1-R-p4*q*q)/(1-q*q)+2*R/(1+q*q)+4*p4*q*q/(1+q**4)
 for _ in range(12):
  P=np.maximum(ndtr(y)-2*owens_t(y,g),1e-100)
  ph=np.exp(-y*y/2)/np.sqrt(2*np.pi)
  b=ph*ndtr(g*y)/P
  db=-y*b+ph*g*np.exp(-.5*(g*y)**2)/np.sqrt(2*np.pi)/P-2*b*b
  C=((s-q)*w*b).sum(axis=0)
  L=K*C+x*q*z/(1+q*q)+p4*q**3*(z/x+2*m)/(1+q**4)
  f=y+(1+r)*b-u-(s-q)*L
  def J(i,j):return (1+(1+r[i])*db[i] if i==j else 0)-(s[i]-q)*K*(s[j]-q)*w[j]*db[j]
  A,B,E,D=J(0,0),J(0,1),J(1,0),J(1,1)
  y-=np.clip(np.array([D*f[0]-B*f[1],A*f[1]-E*f[0]])/(A*D-B*E),-.5,.5)
 return y
def clean(t,x,q):
 m=iv.phi(t)/iv.Phi(t);u=t+m;R=x.sqr();d=1-R;zm=R*m*u;z=1+zm
 Y=numeric(t.mid(),x.mid(),q.mid(),2)-t.mid();C=IV(0);g=IV(0)
 for i,s in enumerate((1,-1)):
  h=IV(Y[i]);y=t+h;w=(1+s*q)/2;corr=s*q*(R+d*q.sqr())
  p=iv.Phi2(y,y,corr);b=iv.phi(y)*iv.Phi(y*iv.sqrt((1-corr)/(1+corr)))/p
  C=C+w*(s-q)*b
  g+=w*(iv.log(p)-2*iv.log(iv.Phi(t))-2*b*h-(b-m).sqr()-corr*b.sqr())
 g+=d*C.sqr()/(1-q.sqr())+(q*zm+2*x*C)*(q*(2+zm)+2*x*C)/(2*(1+q.sqr()))
 D=m+C/q;a=eta/(2*(1-eta))
 g+=a*q.sqr()*((q*(zm+2*x*m)+4*x*C)*(q*(2+zm+2*x*m)+4*x*C)/(1+q**4)-4*R*C.sqr()/(1-q.sqr()))
 W4=(z+2*x*m+4*x*C/q).sqr()/(1+q**4)-4*R*(C/q).sqr()/(1-q.sqr())
 # Positive residual upper if any order beats the 4-reference.
 ex=np.maximum(0,(-W4).hi); power=q
 for k in range(6,129,2):
  ex=np.maximum(ex,((power*(z-2*x*m+k*x*D)).sqr()/(1+q**k)-W4).hi);power=power*q
 ex=np.maximum(ex,((power*((z-2*x*m).abs()+130*x*D.abs())).sqr()-W4).hi)
 yy=q.sqr(); f=1/(2*(1+yy));pw=1
 for i in range(15):
  f=f+pw*iv.const(Fraction(1,(2*i+3)*(2*i+4)));pw=pw*yy
 gm=IV(np.maximum(((1+yy.sqr())*f).lo,((1/iv.const('.488759346943')-1)/2).lo))
 return (g+q**4*(a*IV(ex)-(gm-a)/(1+q**4))).hi

def cancel(t,x,q):
 m=iv.phi(t)/iv.Phi(t);u=t+m;R=x.sqr();d=1-R;zm=R*m*u;z=1+zm
 a=eta/(2*(1-eta))
 # Trial at the upper endpoint, with the linear terms cancelled identically.
 D=x*q*z/(1+q.sqr())+4*a*x*q**3*(z+2*x*m)/(1+q**4)
 g=IV(0);C=IV(0)
 for s in (1,-1):
  y=t+(s-q)*D;w=(1+s*q)/2;corr=s*q*(R+d*q.sqr())
  p=iv.Phi2(y,y,corr);b=iv.phi(y)*iv.Phi(y*iv.sqrt((1-corr)/(1+corr)))/p
  C=C+w*(s-q)*b
  g+=w*(iv.log(p)-2*iv.log(iv.Phi(t))-(b-m).sqr()-corr*b.sqr())
 g+=d*C.sqr()/(1-q.sqr())+2*R*C.sqr()/(1+q.sqr())+16*a*R*q.sqr()*C.sqr()/(1+q**4)
 g+=q.sqr()*zm*(2+zm)/(2*(1+q.sqr()))+a*q**4*(zm+2*x*m)*(2+zm+2*x*m)/(1+q**4)
 W4=(z+2*x*m+4*x*C/q).sqr()/(1+q**4)-4*R*(C/q).sqr()/(1-q.sqr())
 # Geometric decrease for k>=6, here q<=.65.
 hi=(q*(z+4*x*m+6*x*(C/q).abs())).sqr()
 cb=iv.const('.49');A=(1-eta)/R
 gap=IV(np.maximum(0,(A-2+(1-eta)).lo))
 # Use a lower dividing value 0.999 to give strict separation on the other side.
 B=(u-iv.const('.999')/x)/m
 den=IV(np.maximum(1.,B.hi))
 gamma=gap.sqr()/(cb*(cb/R)*den)
 g+=q**4*(gamma*(hi-W4)+(a-(1/iv.const('.488759346943')-1)/2)/(1+q**4))
 # Low branch evaluated by the same adaptive frozen endpoint routine.
 return np.where((hi.hi<W4.lo)&(q.hi<=.65)&(t.lo>=3),g.hi,np.inf)

def mid(t,x,q,mode):
 global ZFIX
 if mode!=2:return mid_main(t,x,q,mode)
 v=clean(t,x,q);bad=~(v<0)
 cand=bad&(t.lo>=3)&(q.hi<=.65)
 if cand.any():
  sub=cancel(t[cand],x[cand],q[cand])
  ids=np.flatnonzero(cand)[sub<0]
  if len(ids):
   ZFIX=iv.const('.999')+IV(np.zeros(len(ids)))
   # Use an exactly represented scalar upper endpoint.
   ZFIX=IV(ZFIX.hi)
   _,low=mid0(t[ids],x[ids],q[ids],5)
   v[ids]=np.minimum(v[ids],np.maximum(sub[sub<0],low))
 bad=~(v<0)
 if bad.any():
  _,w=mid_main(t[bad],x[bad],q[bad],mode)
  v[bad]=np.minimum(v[bad],w)
 return None,v
def mid_main(t,x,q,mode):
 global ZFIX
 skip,res=mid0(t,x,q,mode)
 if mode not in (1,2):return skip,res
 bad=~(res<0)
 if bad.any():
  def subset(v):return IV(v.lo[bad],v.hi[bad])
  T,X,Q=map(subset,(t,x,q))
  m=iv.phi(T)/iv.Phi(T);d=1-X.sqr();u=T+m
  ZFIX=IV(np.minimum(np.minimum((X*(u-2*d*m)).hi,(1+X.sqr()*m*u).hi),(X*(u+2*d*m)-2*(1-eta)*d.sqr()*m/(eta*X)).hi))
  _,v=mid0(T,X,Q,5)
  res[bad]=np.minimum(res[bad],v)
 return skip,res
def mid0(t,x,q,mode):
 skip,m,r,z=params(t,x,mode)
 Y=numeric(t.mid(),x.mid(),q.mid(),mode)
 def run(v,n):return trial(*[Jet.var(i,b,3,n) for i,b in enumerate(v)],mode,Y)
 v=[t,x,q]; c=[IV(b.mid()) for b in v];d=[a-b for a,b in zip(v,c)]
 M,Cm=run(c,1);F,C=run(v,2)
 D=m+C.c[0]/q
 # q^((k-4)/2) times [z - 2xm + xkD], k=4,6,...
 cost=0;alt=0;power=IV(1)
 slope=0;ex=0;high=-np.inf
 for k in range(4,129,2):

  W=((power*(z-2*x*m+x*k*D)).sqr()/(k*(1+q**k)))
  W-=power.sqr()*x.sqr()*(C.c[0]/q).sqr()/(1-q.sqr())
  cost=np.maximum(cost,(W*k).hi)
  alt=np.maximum(alt,W.hi)
  if k==4:W4=IV(W.hi);wm=W*4
  else:
   high=np.maximum(high,(k*W-wm).hi);ex=np.maximum(ex,high)
  if k==4:pass
  else:slope=np.maximum(slope,((W-W4)/(k-4)).hi)
  power=power*q
 cost=np.maximum(cost,(power*((z-2*x*m).abs()+x*130*D.abs())).sqr().hi)
 high=np.maximum(high,((power*((z-2*x*m).abs()+x*130*D.abs())).sqr()-wm).hi)
 ex=np.maximum(ex,((power*((z-2*x*m).abs()+x*130*D.abs())).sqr()-wm).hi)
 tail=(power*((z-2*x*m).abs()+x*130*D.abs())).sqr()/130
 alt=np.maximum(alt,tail.hi)
 slope=np.maximum(slope,((tail-W4)/126).hi)
 main=eta/(2*(1-eta))*IV(cost)
 # Do not evaluate the discarded reciprocal on boxes touching zero.
 xx=x.sqr()
 den=IV(np.where(x.lo>0,xx.lo,1.),np.where(x.lo>0,xx.hi,1.))
 other=(1-xx)*IV(alt)/den
 penalty=IV(np.where(x.lo>0,np.minimum(main.hi,other.hi),main.hi))
 amin=IV(np.maximum(((1-eta)/den).lo,(2/(1+den)).lo))
 def costB(A):return (t+m-iv.sqrt(A))/m+2*(A-1)
 B=IV(np.maximum(costB(amin).hi,costB(iv.const(".49")/den).hi))
 lp=((1-xx)*W4+IV(slope)*(B-2*(1-xx)))/den
 penalty=IV(np.where(x.lo>0,np.minimum(penalty.hi,lp.hi),penalty.hi))
 def taylor(M,F,p):
  out=M.c[0]+p*c[2]**4
  for i in range(3):
   out+=(M.c[i+1]+(4*p*c[2]**3 if i==2 else 0))*d[i]
   for j in range(i+1):
    k=F.coef([int(i==l)+int(j==l) for l in range(3)])
    if i==j==2:k=k+6*p*q.sqr()
    out+=k*(d[i].sqr() if i==j else d[i]*d[j])
  return out
 old=taylor(M,F,penalty)
 if mode!=2:return skip,old.hi
 def four(v,C,n):
  t,x,q=[Jet.var(i,b,3,n) for i,b in enumerate(v)]
  m=t.phi()/t.Phi();R=x*x;z=1+R*m*(t+m)
  return q.sqr()*((q*(z+2*x*m)+4*x*C).sqr()/(1+q.sqr().sqr())-4*R*C.sqr()/(1-q.sqr()))
 scale=eta/(2*(1-eta))
 m4=four(c,Cm,1);f4=four(v,C,2)
 # If the 4-reference is negative, a zero weight is also available.
 ex=np.maximum(ex,(-wm).hi)
 cb=iv.const('.49');excess=IV(np.maximum(0,(2*amin-4+2*(1-eta)).lo))
 gamma=excess.sqr()/(4*cb*(cb/den)*B)
 saving=IV(np.where((wm.lo>=0)&(x.lo>0)&(B.lo>0),np.maximum(0,gamma.lo),0))*IV(np.minimum(high,0))
 other=taylor(M+m4*scale,F+f4*scale,scale*IV(ex)+saving)
 return skip,np.minimum(old.hi,other.hi)
def fourth(t,x):
 R=x*x;m=iv.phi(t)/iv.Phi(t);u=t+m;r=m*u;v=1-r
 k=m*(u.sqr()-v);l=m*(3*u+m-u**3-4*m*u.sqr()-m.sqr()*u);z=R*r
 A=-IV(7)/12+2*z-1.5*z.sqr()-2*(x**3)*k/3+R.sqr()*(l-3*k.sqr()/v)/12
 A+=R**3*(k.sqr()/(2*v)-r*l/2+k.sqr()/6+x*k*l/3)
 A+=R**4*(l.sqr()/24+l*r.sqr()/4+r**4/4-r.sqr()*k.sqr()/(4*v))
 H=x-R*m
 b20=k*H*H/2+R*(r*r-m*(m*v-u*r))*H+R*R*(t*m*m-t*t*m*r+2*m*m*m*r)/2
 opt=(-x*v+R*r*x-b20)/v
 return A+r*v*(opt+x/2).sqr()

if __name__=='__main__':
 if sys.argv[1:] == ['near']:
  for mode in [0,1,2]: cover(mode,True)
 elif sys.argv[1:] == ['mid']:
  for mode in [2,4,1,0,3]: cover(mode,False)
 else: raise SystemExit('Select near or mid')
 print('PASS')
