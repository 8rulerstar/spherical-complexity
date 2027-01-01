import time
from tc import *
for a,rho in((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8')):
    w=wa(a)
    for b in(2560,40960,655360,10**7,10**8):
        X=mix(a,rho,b);t=time.time();out=[]
        for kind,val in(('T',0),('T','.01'),('T','.1'),('n','.8'),('n','.95')):
            e=near_eps(X,b,kind,val)
            if e is None:out.append('none');continue
            n,T=nT(X,e);out.append('%s=%s: n %s T %s R %s x %s'%(kind,val,mp.nstr(n,4),mp.nstr(T,4),mp.nstr(b*e,5),mp.nstr(e*sqrt(mpf(b)),4)))
        print(a,rho,b,'w',mp.nstr(w,4),'|',' | '.join(out),'%.1fs'%(time.time()-t),flush=True)
