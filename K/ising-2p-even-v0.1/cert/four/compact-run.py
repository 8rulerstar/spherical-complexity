from compact6 import *
from axisnear import bound
def run(kind):
 T=np.linspace(1,1.875,29) if kind=='crit' else np.linspace(.46875,1,18)
 X=np.linspace(.625,1,17);Q=np.linspace(0,.125,9)
 rows=np.array([[a,b,c,d,l,h] for a,b in zip(T,T[1:]) for c,d in zip(X,X[1:]) for l,h in zip(Q,Q[1:])])
 total=0;start=time.time()
 for j in range(30):
  rest=[]
  for z in np.array_split(rows,math.ceil(len(rows)/4096)):
   t=IV(z[:,0],z[:,1]);x=IV(z[:,2],z[:,3])
   if kind=='crit':
    w,C=expand(z,kind,6);v=fourth(t,x)+IV(np.maximum(0,w.hi))/64
   else:
    _,w,A,C=bound(z,'axis');v=IV(w)+32*IV(np.minimum(A,0))
   m=iv.phi(t)/iv.Phi(t);u=t+m;R=x*x
   skip=(x*(u-2*(1-R)*m)-1-R*m*u).lo>0
   ok=skip | ((v.hi<-.0009765625)&(C<.3125)&np.isfinite(v.hi))
   total+=int(ok.sum());zz=z[~ok]
   i=2*np.argmax((zz[:,1::2]-zz[:,::2])*[1,1.25,3],axis=1)
   a=zz.copy();b=zz.copy();ar=np.arange(len(i))
   a[ar,i+1]=b[ar,i]=(zz[ar,i]+zz[ar,i+1])/2
   rest.extend((a,b))
  rows=np.concatenate(rest)
  print(j,total,len(rows),round(time.time()-start,1),flush=True)
  if not len(rows):print('PASS');return
  if len(rows)>100000:break
 print(rows[:2]);raise SystemExit(1)
run(sys.argv[1])
