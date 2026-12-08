"""Multi-replica rank-one path search at the fixed long-path thermal comparison."""
from combined_scout import *
from math import floor,comb
def scan():
    e=.760;st=Trial(e,den=80,path=path(DEFS[e],e));B=st.B;Q=st.q[-1];x,w=spec(e);lw=np.log(np.maximum(1e-280,w));m=2*e
    base=st.rec(0,0)+B*B*(1-Q)**2/4-B*np.dot(st.c,np.diff(st.q**2))/4-B*e
    for frac in [.08,.105,.13,.155,.18,.2,.23]:
        b=B*frac;T=np.exp(-2*b*x);mean=w@T;sl=st.slope(b);A0=sl*np.exp(-2*b*(B-b)*(1-Q))
        def fail(L0,coeff=False):
            X=np.array([x-m,L0-T])
            def fun(z):
                sc=lw+z@X;L=logsumexp(sc);return L,X@np.exp(sc-L)
            sol=minimize(fun,[-.2,1.],jac=True,bounds=[(-1.,1.),(0,20)],method='L-BFGS-B',options={'ftol':1e-15,'gtol':2e-10})
            return sol.x if coeff else Udict[e]+sol.fun
        if fail(A0)>base:continue
        # Choose common threshold with a small margin below the single-state upper, then optimize f and k.
        L=brentq(lambda t:fail(t)-base+1.2e-5,A0,mean)
        best=(base,None)
        for k in range(1,min(12,1+int(1/frac))):
            b0=B-k*b
            if b0<0:continue
            def score(f,ret=False):
                z=f/((1-f)*sl);g=2*(f-f*f/L)
                c=-2*k*f*b0*b*(1-f-Q)-2*comb(k,2)*g*b*b*(1-g-Q)
                val=st.rec(z,b,k)-st.rec(0.,0.)-k*f*np.log(z)+c+k*(f*np.log(f/L)-f+(2*b*2.001+1/(2*(1-f/L)))*f*f/L)
                return (z,base+val) if ret else val
            opt=minimize_scalar(score,bounds=(1e-6,.0015),method='bounded',options={'xatol':1e-10})
            z,R=score(opt.x,True)
            if R<best[0]:best=(R,[k,frac,L,opt.x,z,*fail(L,True)])
        print(frac,best,flush=True)
if __name__=='__main__':scan()
