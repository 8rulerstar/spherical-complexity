"""Variance-reoptimized scalar entropy trial for a Laplace-deficient class."""
from combined_scout import *
from scipy.special import roots_legendre
def search(e):
    if e==.763:S=Trial(e,den=90)
    else:S=Trial(e,den=90,path=path(DEFS[e],e))
    B=S.B;Q=S.q[-1];d=2-2*e;m=2*e;x,w=roots_legendre(256);x=(x+1)*6;w*=6;lnw=np.log(w)-.5*np.log(2*np.pi)-x*x/2
    prev=[]
    for frac in np.arange(.06,.33,.015):
        b=B*frac;L=S.slope(b)*np.exp(-2*b*(B-b)*(1-Q));T=np.exp(-2*b*x)
        def score(z):
            u,el,t=z;g=-u*u/(2*(1+u)*d)
            F=(np.log1p(u)-u+u*u/2)/2
            qscore=lnw+el*x+g*x*x-t*T
            return np.log(2)+logsumexp(qscore)-el*m+m*m/4-g*(m*m+d*(1+u))-F+t*L
        z=minimize(score,[.3,1.5,1.],bounds=[(.001,.999),(0.,4.),(0.,100.)],tol=1e-13)
        prev.append((z.fun,frac,L,z.x))
    print(e,min(prev,key=lambda r:r[0]),flush=True)
if __name__=='__main__':
    for e in [.760,.762,.763]:search(e)
