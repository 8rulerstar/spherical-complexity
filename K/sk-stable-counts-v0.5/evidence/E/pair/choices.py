"""[수치만] Independent conditional integral checks and strict moment trials."""
import sys,math,csv
sys.dont_write_bytecode=True
from pair import one,moments,evaluate,solve,P,PHI
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import erf
from scipy.optimize import brentq,minimize_scalar,root
def quad_mom(a,r,l,g):
    vi=1/(2/(1+r)-4*g);vc=1/(2/(1-r)-4*g)
    m=vi*(2*l+2*a/(1+r));si=math.sqrt(vi);sc=math.sqrt(vc)
    logK= -.5*math.log((1-2*g*(1+r))*(1-2*g*(1-r)))+.5*m*m/vi-a*a/(1+r)
    def integrand(t):
        z=t/sc;w=erf(z/math.sqrt(2));v=vc*(w-2*z*PHI(z))
        return PHI((t-m)/si)/si*np.array([w,w*t,w*t*t+v])
    r=quad_vec(integrand,0,np.inf,epsabs=4e-12,epsrel=4e-12)[0]
    return math.log(r[0])+logK,r[1]/r[0],r[2]/r[0]
def quad_solve(e,q,M,initial):
    w=(1+q)/2;v=1-w
    def eq(x,rate=False):
        a,b,l,g=x
        jp,mp,sp=quad_mom(a,q,l,g);jm,mm,sm=quad_mom(b,-q,l,g)
        if rate:return math.log(2)-w*math.log(w)-v*math.log(v)-(a*a+b*b)/2+w*jp+v*jm-2*l*2*e-2*g*M
        return [mp/2-a,mm/2-b,w*mp+v*mm-2*e,w*sp+v*sm-M]
    xx=root(eq,initial,tol=9e-12);return xx.x,eq(xx.x,True),max(abs(a) for a in eq(xx.x))
def get(e,q,slack=0.):
    l,g,S,_,_,M=one(e)
    x=np.array([e,e,l,g])
    for z in np.linspace(0,q,max(3,int(q*8))):x=solve(z,e,M-slack,x)
    eq,R,dual,mean,m2=evaluate(x,q,e,M-slack)
    return x,R-2*S
def top(e):
    fn=lambda q:-get(e,q)[1]
    opt=minimize_scalar(fn,bounds=(.5,.96),method='bounded',options={'xatol':3e-9})
    return opt.x,-opt.fun
if __name__=='__main__':
    e0=brentq(lambda e:top(e)[1],.74,.75,xtol=4e-10)
    print('[수치만] finite overlap crossing',e0,top(e0))
    with (P/'trials.csv').open('w') as fp:
        wr=csv.writer(fp);wr.writerow(['level','e','q','variance_slack','a_plus','a_minus','lambda_pair','gamma_pair','single_lambda','single_gamma','hard_excess','independent_excess','independent_error','param_diff'])
        for e,q,sl in [(.69,.56,0),(.70,.92,0),(.72,.99,0),(.74,.85,0),(.745,.79,1e-5),(.747,.81,1e-5),(.75,.83,1e-5)]:
            x,F=get(e,q,sl);l,g,S,_,_,M=one(e)
            y,ff,er=quad_solve(e,q,M-sl,x+np.array([.0007,-.001,.001,-.0005]))
            wr.writerow(['[수치만]',e,q,sl,*x,l,g,F,ff-2*S,er,max(abs(x-y))])
            print('[수치만]',e,q,F,ff-2*S,er)
