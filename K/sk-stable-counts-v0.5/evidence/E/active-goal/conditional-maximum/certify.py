"""Directed single-row Gaussian integrals for a fixed-overlap maximum comparison."""
from math import comb
import csv
from pathlib import Path
from flint import arb as A,ctx
from trials import trial,brentq,roots_legendre,np,ndtr,phi,sqrt
ctx.prec=145;P=Path(__file__).absolute().parent
PI=A.pi();SQ2=A(2).sqrt();NORM=(2*PI).sqrt()
def Phi(x):return (-x/SQ2).erfc()/2
def density(x):return (-x*x/2).exp()/NORM
def mv(t):
 h=density(t)/Phi(t);m=t+h
 return m,1-m*h
def bounds_shape(e,profile):
 m=2*e;d=2-m
 def ap(u):return 1+u*u/((1+u)*d)
 def shape(a):
  l,r=A('1.25'),A('1.8')
  for i in range(90):
   mid=(l+r)/2;g=mv(mid)[0]-m*a.sqrt()
   if g<0:l=mid
   elif g>0:r=mid
   else:break
  return l.union(r)
 if profile=='ordinary':return A(1),shape(A(1)),A(0)
 l,r=A('.2'),A('.6')
 def test(u):
  a=ap(u);t=shape(a)
  return mv(t)[1]/a-d*(1+u)
 assert test(l)>0>test(r)
 for i in range(58):
  mid=(l+r)/2
  if test(mid)>0:l=mid
  else:
   assert test(mid)<0
   r=mid
 u=l.union(r);a=ap(u);return a,shape(ap(l)).union(shape(ap(r))),u

n=12;parts=32;length=A(8);rad=A('.5')
gauss=[A.legendre_p_root(n,j,weight=True) for j in range(n)]
nodes=[(length*(j+(x+1)/2)/parts,length*w/(2*parts)) for j in range(parts) for x,w in gauss]
def run(e,p,q,c,z0,joint):
 m=2*e;delta=(1-q)/2;a,t,u=bounds_shape(e,p);v=mv(t)[1]/a
 f=[(x,w*a.sqrt()*density(a.sqrt()*x-t)/Phi(t)) for x,w in nodes]
 def integrals(z):
  M=H=G=A(0)
  for x,w in f:
   h=(z-q*x)/c;prob=w*Phi(h)
   M+=prob;H+=x*prob;G+=w*density(h)
  im=q*rad/c
  sup=a.sqrt()/Phi(t)*(a*rad*rad/2).exp()*(1+im)*(im*im/2).exp()*(length+rad+1)
  quadrature=length*sup*(length/(parts*rad))**(2*n)/((2*n+1)*comb(2*n,n)**2)
  assert z<A('.1') and c<A('.25') and q>A('.93') and m<2
  tail=2*((-((q*length-z)/c)**2/2).exp())
  err=A(0,(quadrature+tail).upper())
  return M+err,H+err,G+err
 l,r=z0-A('.00000003'),z0+A('.00000003')
 ml,hl,gl=integrals(l);mr,hr,gr=integrals(r)
 assert ml<delta<mr
 # H is positive and monotone; Gaussian-density moment is evaluated over the whole quantile box.
 G=integrals(l.union(r))[2];H=hl.union(hr)
 tau=-2*(H-m*delta)/v.sqrt()
 base=e-e*(1-q)**2-2*(q*H-c*G)
 if joint:
  assert c*c+tau*tau<q*(1-q)
  base-=u*u/(1+u)*tau*tau/2
 return base,tau
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required')
 data=[]
 for es,p,qs,c_text,z0,joint,lo,hi in [
 ('.75','ordinary','.94','', '.05179360939055',False,'.75350','.75353'),
 ('.75','spectral','.95','', '.05728811618331',False,'.75245','.75248'),
 ('.761','ordinary','.943','', '.05468586539082',False,'.76409','.76412'),
 ('.762','spectral','.958','', '.05718980361907',False,'.76385','.76388'),
 ('.763','spectral','.964','.1755','.05364922409936',True,'.76412','.76418'),
 ('.76317','spectral','.964','.1755','.05385784336379',True,'.76429','.76434')]:
  e,q=A(es),A(qs);c=A(c_text) if c_text else (q*(1-q)).sqrt()
  val,tau=run(e,p,q,c,A(z0),joint)
  assert A(lo)<val<A(hi),(es,p,val,lo,hi)
  assert not val>A(hi)
  if e>A('.76'):assert val>A('.76344')
  print(es,p,'prefix' if joint else 'row','q',qs,'maximum lower',val,'field residual overlap',tau,flush=True)
  data.append([es,p,'prefix' if joint else 'row',qs,c_text,str(val),str(tau),lo,hi])
 with (P/'certificate.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['e','row_law','condition','q','fixed_c_if_applicable','enclosure_of_trial','field_overlap','outward_lo','outward_hi']);w.writerows(data)
