"""Retune the variance/field tilt to the actual Laplace-deficient target."""
from multigate import *
from scipy.special import roots_legendre
def run():
    e=.760;st=Trial(e,den=64,path=path(DEFS[e],e));B=st.B;Q=st.q[-1];d=2-2*e;m=2*e;xx,ww=roots_legendre(256)
    x=(xx+1)*6;w=ww*6;lnw=np.log(w)-.5*np.log(2*np.pi)-x*x/2
    base=st.rec(0,0)+B*B*(1-Q)**2/4-B*np.dot(st.c,np.diff(st.q**2))/4-B*e
    for frac in [.08,.105,.125,.13,.14,.15,.155,.17,.18,.2]:
        b=B*frac;k=int(1/frac);T=np.exp(-2*b*x);Cc=st.slope(b)
        A0=Cc*np.exp(-2*b*(B-b)*(1-Q))
        def poor(L,detail=False):
            def score(z):
                u,el,t=z;g=-u*u/(2*(1+u)*d);F=(np.log1p(u)-u+u*u/2)/2
                return np.log(2)+logsumexp(lnw+el*x+g*x*x-t*T)-el*m+m*m/4-g*(m*m+d*(1+u))-F+t*L
            z=minimize(score,[.24,1.24,1.],bounds=[(.01,.99),(0.,4.),(0.,20.)],tol=1e-13)
            return z.x if detail else z.fun
        if poor(A0)>.025235:continue
        L=brentq(lambda a:poor(a)-.025233,A0,.95);candidate=(np.inf,None)
        for j in range(1,k+1):
            b0=B-j*b
            def obj(f,details=False):
                z=f/((1-f)*Cc);g=2*(f-f*f/L)
                cost=-2*j*f*b0*b*(1-f-Q)-2*comb(j,2)*g*b*b*(1-g-Q)
                rich=st.rec(z,b,j)-st.rec(0,0)-j*f*np.log(z)+cost+j*(f*np.log(f/L)-f+(2*b*2.001+1/(2*(1-f/L)))*f*f/L)
                cross=4*2.001*j*b*.03621*.000340615*f/L
                return (z,rich,cross) if details else base+rich+cross-.0000295534
            ob=minimize_scalar(obj,bounds=(1e-6,.0025),method='bounded',options={'xatol':1e-11})
            if ob.fun<candidate[0]:candidate=(ob.fun,[frac,j,L,ob.x,*obj(ob.x,True),*poor(L,True)])
        print(candidate,flush=True)
if __name__=='__main__':run()
