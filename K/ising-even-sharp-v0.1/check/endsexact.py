from backend import IV,iv,np,sys
if not __debug__:raise SystemExit('Enable assertions')
def scalar(t):
 m=iv.phi(t)/iv.Phi(t);u=t+m
 return m,u,m*u
def entropy(q):
 p=(1-IV(q))/2
 return -p*iv.log(p)-(1-p)*iv.log(1-p)
delta=iv.const('.511240653058');c=1-delta;a=iv.sqrt(c)
assert scalar(IV(.46875))[1].hi<1
for l,h,q in [(.46875,1,.9375),(1,6.5,.984375)]:
 grid=np.linspace(l,h,1+int((h-l)*1024))
 t=IV(grid[:-1],grid[1:]);m,u,r=scalar(t)
 lower=(a-2*IV(np.minimum((1-c/u.sqr()).hi,1))*r).lo.min()
 upper=0.;S=1.;base=iv.log(2*iv.Phi(t))+m.sqr()/2-r/2
 for y in np.linspace(.0625,1,241)[:-1]:
  x=IV(y,y+1/256);R=x.sqr();cmin=IV(np.maximum(c.lo,(2*R/(1+R)).lo))
  Amin=cmin/R
  L=2*(R+Amin*((1-R).sqr()/delta-1))
  Llo=np.where(((1-R).sqr()/delta-1).lo>=0,L.lo,0.)
  e1=(u-IV(Llo)*m)/(2*iv.sqrt(Amin))
  e2=IV(np.maximum(((1+R*r)/(2*iv.sqrt(cmin))+(iv.sqrt(Amin)-1/iv.sqrt(Amin))*m).hi,((1+R*r)/2+(1/x-x)*m).hi))
  U=IV(np.minimum(e1.hi,e2.hi))
  good=(U.hi>=.5)
  if good.any():
   upper=max(upper,U.hi.max())
   for e in (IV(.5),U):
    s=base+iv.sqrt(Amin)*m*e-e.sqr()
    S=min(S,s.lo[good].min())
 print(l,h,lower,upper,S,entropy(q)); assert lower>0 and S>entropy(q).hi
assert (a/scalar(IV(6.5))[1]).lo>.0625
