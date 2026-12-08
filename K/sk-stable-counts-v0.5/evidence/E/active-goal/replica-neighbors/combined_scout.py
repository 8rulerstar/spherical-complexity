"""Coordinate search in the field-Laplace and two-replica temperature allocations."""
from deficient import *
from path_scout import path
from scipy.special import xlogy
from scipy.optimize import minimize_scalar
DEFS={.760:[5.30544,1.00283,.94264],.762:[7.41726,1.00138,.97005],.763:[14.208793822,1.00046,.992104190911]}
Udict={.760:.027558934036,.762:.0245720,.763:.023008254887}
def search(e,mode):
    st=Trial(e,den=150,path=path(DEFS[e],e) if mode=='many' else None)
    B=st.B;Q=st.q[-1];x,w=spec(e);lw=np.log(np.maximum(1e-280,w));m=2*e
    U=Udict[e]
    base=st.rec(0.,0.)+B*B*(1-Q)**2/4-B*np.dot(st.c,np.diff(st.q**2))/4-B*e
    best=(base,None);K=2.001
    for frac in np.arange(.065,.356,.015):
        b1=B*frac;b0=B-b1;T=np.exp(-2*b1*x);meT=w@T;phi=st.slope(b1);A0=phi*np.exp(-2*b1*b0*(1-Q))
        if A0>=meT: continue
        def poor(L0,details=False):
            Y=np.array([x-m,L0-T])
            def fun(z):
                score=lw+z@Y;tot=logsumexp(score);return tot,Y@np.exp(score-tot)
            opt=minimize(fun,[0.,1.],jac=True,bounds=[(-2,2),(0,40)],method='L-BFGS-B',options={'ftol':1e-15,'gtol':1e-10})
            if details:return opt.x
            return U+opt.fun
        if poor(A0)>base: continue
        def rich(L0,ret=False):
            lin=np.log(L0/A0);quad=2*b0*b1+(2*b1*K+.51)/L0
            f=min(.9*(1-Q),.002,lin/(2*quad));z=f/((1-f)*phi)
            corrected=(st.rec(z,b1)-st.rec(0.,0.))-f*np.log(z)-2*f*b0*b1*(1-f-Q)+f*np.log(f/L0)-f+(2*b1*K+1/(2*(1-f/L0)))*f*f/L0
            return (base+corrected,f,z) if ret else base+corrected
        l0=brentq(lambda l:rich(l)-poor(l),A0*(1+1e-10),meT)
        R,f,z=rich(l0,True);p0=poor(l0,True)
        if R<best[0]:best=(R,[frac,l0,f,z,*p0,base,phi,A0])
    print(e,mode,best,flush=True)
if __name__=='__main__':
    for en in [.760,.762,.763]:
        for mode in ['three','many']:search(en,mode)
