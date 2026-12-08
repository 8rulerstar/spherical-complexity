"""[수치만] Symmetric correlated orthant moments and microcanonical pair trials."""
import os,sys
sys.dont_write_bytecode=True
for n in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):os.environ[n]='1'
import math,csv
from pathlib import Path
import numpy as np
from scipy.special import ndtr,owens_t,xlogy
from scipy.optimize import brentq,root,least_squares
P=Path(__file__).parent
PHI=lambda x:math.exp(-x*x/2)/math.sqrt(2*math.pi)
def one(e,slack=0.):
    mu=2*e;var=2-mu-slack;M=mu*mu+var
    def at(t):
        s=PHI(t)/ndtr(t);return t+s,1-s*(t+s)
    t=brentq(lambda t:at(t)[1]/at(t)[0]**2-var/mu**2,-3,8,xtol=8e-15)
    A=(at(t)[0]/mu)**2;k=t*math.sqrt(A);lam=k-e;g=(1-A)/2
    I=-.5*e*e-.5*math.log(A)+k*k/(2*A)+math.log(ndtr(t))
    S=math.log(2)-e*e/2+I-lam*mu-g*M
    return lam,g,S,A,t,M
def moments(a,r,l,g):
    u=1+r;w=1-r;vp=u/(1-2*g*u);vm=w/(1-2*g*w)
    if min(vp,vm)<=0:raise ValueError('precision')
    sig=math.sqrt((vp+vm)/2);rho=(vp-vm)/(vp+vm);b=a/u+l;m=b*vp;t=m/sig
    if abs(rho)>=1:raise ValueError('singular')
    z=math.sqrt((1-rho)/(1+rho))
    prob=ndtr(t)-2*owens_t(t,z)
    if prob<=1e-295:raise ValueError('tail')
    pt=2*PHI(t)*ndtr(t*z)/prob
    pr=math.exp(-t*t/(1+rho))/(2*math.pi*math.sqrt(1-rho*rho)*prob)
    mean=m+vp*pt/(2*sig)
    ds2=vp*vp+vm*vm
    dt=2*m*vp/sig-t*ds2/(2*sig*sig)
    dr=2*((vp*vp-vm*vm)-rho*ds2)/(vp+vm)
    second=m*m+sig*sig+(pt*dt+pr*dr)/2
    J=-a*a/u-.5*math.log((1-2*g*u)*(1-2*g*w))+b*b*vp+math.log(prob)
    return J,mean,second
def evaluate(x,q,e,M):
    z,y,l,g=x
    jp,mp,sp=moments(z,q,l,g);jm,mm,sm=moments(y,-q,l,g)
    w=(1+q)/2;v=1-w
    mean=w*mp+v*mm;m2=w*sp+v*sm
    H=math.log(2)-xlogy(w,w)-xlogy(v,v)
    true=H-(z*z+y*y)/2+w*(jp-2*l*mp-2*g*sp)+v*(jm-2*l*mm-2*g*sm)
    dual=H-(z*z+y*y)/2+w*jp+v*jm-2*l*(2*e)-2*g*M
    return np.array([mp-2*z,mm-2*y,mean-2*e,m2-M]),true,dual,mean,m2
def solve(q,e,M,last):
    def residual(x):
        try:
            return evaluate(x,q,e,M)[0]
        except (ArithmeticError,ValueError):return np.array([1e5]*4)
    a=root(residual,last,tol=1.e-11)
    if np.linalg.norm(residual(a.x),np.inf)>1e-8:
        a=least_squares(residual,last,bounds=([-5,-5,-80,-80],[5,5,80,.249]),max_nfev=300,xtol=1e-14,ftol=1e-14,gtol=1e-14)
    v=a.x
    if v[-1]>0:
        def energy(y):return residual(np.r_[y,0])[:3]
        b=root(energy,v[:3],tol=1e-11)
        if np.linalg.norm(energy(b.x),np.inf)<1e-8 and evaluate(np.r_[b.x,0],q,e,M)[4]<=M:v=np.r_[b.x,0]
    return v
def soft(q,e,l,g):
    shifts=[]
    for r in (q,-q):
        f=lambda a:moments(a,r,l,g)[1]-2*a
        shifts.append(brentq(f,0,5))
    zz=evaluate([*shifts,l,g],q,e,one(e)[-1])
    return zz[2],shifts
def run():
    energies=[.67213297591,.673,.675,.68,.685,.69,.70,.71,.72,.73,.74,.75,.76]
    qs=sorted(set([*np.round(np.arange(0.,.991,.01),8),.001,.002,.005,.015,.025,.045,.075,.125,.995,.998,.999,.9995,.9999]))
    with (P/'pair-sweep.csv').open('w') as fp,(P/'scan-summary.csv').open('w') as fo:
        wr=csv.writer(fp);wr.writerow(['level','e','q','anneal','hard_pair','hard_minus_product','soft_minus_product','shift_agree','shift_disagree','lambda','gamma','mean','second','cap','residual'])
        ws=csv.writer(fo);ws.writerow(['level','e','anneal','single_lambda','single_gamma','hard_peak_q','hard_peak_excess','soft_peak_q','soft_peak_excess','quartic_q05','interior_excess_at_q5'])
        for e in energies:
            l,g,S,_,_,M=one(e);x=np.array([e,e,l,g]);zz=[]
            for q in qs:
                x=solve(float(q),e,M,x)
                eq,val,dual,mean,m2=evaluate(x,q,e,M)
                er=max(abs(eq[0]),abs(eq[1]),abs(eq[2]),max(0,eq[3]) if x[-1]==0 else abs(eq[3]))
                if er>1e-6:raise RuntimeError((e,q,x,eq))
                sof,ss=soft(q,e,l,g)
                wr.writerow(['[수치만]',e,q,S,val,val-2*S,sof-2*S,*x,mean,m2,M,er]);zz.append((q,val-2*S,sof-2*S))
            hard=max(zz[1:],key=lambda z:z[1]);sw=max(zz[1:],key=lambda z:z[2]);d=dict((q,v) for q,v,s in zz)
            ws.writerow(['[수치만]',e,S,l,g,hard[0],hard[1],sw[0],sw[2],d[.05]/.05**4,d[.5]])
            print(e,S,hard,sw,flush=True);fp.flush();fo.flush()
if __name__=='__main__':run()
