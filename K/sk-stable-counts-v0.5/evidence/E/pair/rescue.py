"""[수치만] Positive margins and tighter field variance at e=.75."""
from pair import P,PHI,moments
import csv,math
import numpy as np
from scipy.special import ndtr,xlogy
from scipy.optimize import brentq,root,least_squares
def one(e,b,slack):
    mu=2*e;V=2-mu-slack;M=V+mu*mu;u=mu-b
    def mv(t):
        s=PHI(t)/ndtr(t);return t+s,1-s*(t+s)
    shape=brentq(lambda t:mv(t)[1]/mv(t)[0]**2-V/u**2,-4,12)
    A=(mv(shape)[0]/u)**2
    if A<1:
        A=1.;shape=brentq(lambda t:mv(t)[0]-u,-5,10)
    k=A*b+shape*math.sqrt(A);l=k-e;g=(1-A)/2
    S=math.log(2)-e*e-.5*math.log(A)+k*k/(2*A)+math.log(ndtr(shape))-l*mu-g*M
    return l,g,S,M
def moment_b(a,r,l,g,b):
    J,m,s=moments(a-b,r,l+2*b*g,g)
    return J+2*(l*b+g*b*b),m+b,s+2*b*m+b*b
def solve(e,b,M,q,initial):
    w=(1+q)/2;v=1-w
    def ev(x,only=True):
        a,c,l,g=x
        try:jp,mp,sp=moment_b(a,q,l,g,b);jm,mm,sm=moment_b(c,-q,l,g,b)
        except (ValueError,ArithmeticError):return np.array([1e4]*4)
        me=w*mp+v*mm;raw=w*sp+v*sm
        eq=np.array([mp-2*a,mm-2*c,me-2*e,raw-M])
        if only:return eq
        val=math.log(2)-xlogy(w,w)-xlogy(v,v)-(a*a+c*c)/2+w*jp+v*jm-2*l*2*e-2*g*M
        return eq,val
    r=root(ev,initial,tol=2e-11).x
    if max(abs(ev(r)))>1e-7:
        r=least_squares(ev,initial,bounds=([-4,-4,-100,-100],[4,4,100,.249]),max_nfev=120,gtol=2e-13,ftol=2e-13,xtol=2e-13).x
    if r[-1]>0:
        y=root(lambda z:ev(np.r_[z,0])[:3],r[:3],tol=1e-11).x
        if ev(np.r_[y,0])[-1]<1e-9:r=np.r_[y,0]
    eq,val=ev(r,False)
    err=max(max(abs(eq[:3])),max(eq[3],0) if r[-1]==0 else abs(eq[3]))
    return r,val,err
def run():
    grid=sorted(set([*np.arange(0,1,.0125),.001,.003,.008,.98,.99,.995,.998,.9995]))
    bs=[0,.0025,.005,.01,.02,.03,.04,.05,.06,.08,.10,.12,.14,.16,.18,.20]
    ds=[0,.001,.0025,.005,.01,.015,.02,.03,.04,.05,.06,.08,.10]
    with (P/'rescue-candidates.csv').open('w') as aa,(P/'rescue-curves.csv').open('w') as bb:
        s=csv.writer(aa);s.writerow(['level','e','margin','extra_variance_slack','allowed_variance','single_rate','q_noncentral_peak','max_excess_q_ge_01','max_excess_q_positive','q_positive_peak','tested_q','max_residual','positive_single_no_positive_sample'])
        t=csv.writer(bb);t.writerow(['level','e','margin','extra_variance_slack','q','single_rate','hard_pair','hard_excess','a','c','l','g','residual'])
        e=.75
        for b in bs:
            for slack in ds:
                l,g,A,M=one(e,b,slack);x=np.array([e,e,l,g]);vals=[];errs=[]
                if A<=0:
                    s.writerow(['[수치만]',e,b,slack,2-2*e-slack,A,'','','','',0,'',0]);continue
                for q in grid:
                    x,R,er=solve(e,b,M,q,x);vals.append((q,R-2*A));errs.append(er)
                    t.writerow(['[수치만]',e,b,slack,q,A,R,R-2*A,*x,er])
                m=max((z for z in vals if z[0]>=.01),key=lambda z:z[1])
                allmax=max(vals[1:],key=lambda z:z[1])
                assert max(errs)<1e-6
                s.writerow(['[수치만]',e,b,slack,2-2*e-slack,A,m[0],m[1],allmax[1],allmax[0],len(grid),max(errs),int(allmax[1]<-1e-13)])
            aa.flush();bb.flush()
if __name__=='__main__':run()
