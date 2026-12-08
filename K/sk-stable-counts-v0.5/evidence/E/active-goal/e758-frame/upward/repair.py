from run import *
import numpy as np
from scipy.optimize import minimize
from flint import arb as R
from decimal import Decimal as Dec
from planes import degree,plane,calc,raw,F,data
from rescue import cert
def run(arg):
    name,en=arg;row=(src/name).read_text().split();lo,hi=row[1:3]
    end=P/f'primary-{en}-{name}'
    if end.exists():return name,'exists'
    extra=P/f'extra-{en}-{lo}-{hi}.txt'
    tag=f'up{en}_{lo}_{hi}'
    basekeys=row[6:]
    pp=P/f'planes-{tag}.txt';ii=P/f'integrals-{tag}.txt'
    d=R(str(2*(D(en)-D('.758'))));env=data(84)
    for count in range(100):
        keys=basekeys+([tag] if pp.exists() else [])
        z=upper.check(lo,hi,keys,R('-1e-10'),1700000,d)
        if z[0]:
            if pp.exists():extra.write_text(tag+'\n')
            end.write_text(f'{lo} {hi} {z[2]}\n')
            return name,(count,z[2])
        q,A,C=upper.witness
        th,lg=plane(q,A,C,np.zeros(degree+2),env)
        tar=np.r_[np.zeros(degree),A,C];f=np.array([(1+q)/2,(1-q)/2])
        G=F(q,A,C)
        if G+f@lg-th@tar>-.001:
            def obj(t):
                h,j=calc(t,q,env,True);return h-t@tar,j-tar
            fit=minimize(obj,th,jac=True,method='BFGS',options={'maxiter':200,'gtol':8e-11})
            for rr in [.02,.06,.2,.5,1]:
                g=th+rr*(fit.x-th);lg2=calc(g,q,env)
                if G+f@lg2-g@tar<-.001 or rr==1:
                    if f@lg2-g@tar < f@lg-th@tar:th,lg=g,lg2
                    break
        txt=[f'{yy:.14g}' for yy in raw(th,env)]
        zz=cert(txt,lg)
        gr=upper.chan.trial(q,A,C);x,y,qq=R(A),R(C),R(q)
        G=upper.chan.total(qq,x,y,gr)+upper.shift.correction(qq,x,y,gr,d)
        score=G- R(txt[-2])*x-R(txt[-1])*y+(1+qq)*R(str(zz[1]))/2+(1-qq)*R(str(zz[3]))/2
        if not score<0:
            print('nonseparating',name,q,A,C,score,flush=True)
            return name,'blocked'
        old=len(pp.read_text().splitlines()) if pp.exists() else 0
        with pp.open('a') as fh:fh.write(' '.join(map(str,[A,C,*txt,*lg]))+'\n')
        with ii.open('a') as fh:fh.write(' '.join(map(str,[old,*zz]))+'\n')
    return name,'exhausted'
if __name__=='__main__':
    en=sys.argv[1];refs=(src/'selected.txt').read_text().splitlines()
    with ProcessPoolExecutor(5) as pool:
        for f,out in pool.map(run,[(f,en) for f in refs]):print(f,out,flush=True)
