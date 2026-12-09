# Variant of r3_local.py: flip probabilities may depend on the two component fields (h^(2)_i, h^(p)_i) of x.
# Palm conditional mean:  E[H_k(m) | h^(2),h^(p),H_2,H_p]/N = M^k y_k + xi_k'(M) Cov(m,h^(k))/a_k,  a_2=c, a_p=(1-c)p/2.
# Palm law: h as in r3_local.palm_fields; h2 = 2y2 + (a2/a)(h-r) + sqrt(a2 ap/a) zeta, zeta~N(0,1) indep; hp = h-h2.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r3_local import palm_fields, Hb, core, F_up
GHx,GHw=np.polynomial.hermite_e.hermegauss(40); GHw=GHw/GHw.sum()

def grid2(e,c,p):
    h,w,y2,yp,a=palm_fields(e,c,p)
    a2=c; ap=(1-c)*p/2; r=2*y2+p*yp
    H=h[:,None]+0*GHx; W=w[:,None]*GHw
    h2=2*y2+(a2/a)*(H-r)+np.sqrt(a2*ap/a)*GHx[None,:]; hp=H-h2
    return h2.ravel(),hp.ravel(),W.ravel(),y2,yp,a2,ap

def ell2(z,G,b2,bp,c,p):
    h2,hp,w,y2,yp,a2,ap=G
    A,B2,Bp=z
    t=np.clip(2*(A+B2*h2+Bp*hp),-700,700); pi=1/(1+np.exp(t)); m=1-2*pi
    M=(w*m).sum()
    C2=(w*m*h2).sum()-M*(w*h2).sum(); Cp=(w*m*hp).sum()-M*(w*hp).sum()
    return (w*Hb(pi)).sum()+b2*(M**2*y2+c*M*C2/a2-y2)+bp*(M**p*yp+(1-c)*p*M**(p-1)/2*Cp/ap-yp), M, (w*pi).sum()

def ell2_star(G,b2,bp,c,p,x0=None):
    best=None
    for s in ([x0] if x0 is not None else [])+[(0.2,1.5,1.5),(0.2,2.0,1.0),(0.2,1.0,2.0)]:
        r=minimize(lambda z:-ell2(z,G,b2,bp,c,p)[0],s,method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-14,maxiter=4000))
        if best is None or r.fun<best.fun: best=r
    v,M,pib=ell2(best.x,G,b2,bp,c,p); return v,best.x,M,pib

def bound2(e,c,p,k=1,b0=None):
    G=grid2(e,c,p); y2,yp=G[3],G[4]; S=float(core.Sigma(e,c,p)); memo={}
    def D(bb):
        P,x=F_up(bb[0],bb[1],c,p,k,memo.get('x'))
        if x is not None: memo['x']=x
        l,z,M,pib=ell2_star(G,bb[0],bb[1],c,p,memo.get('z')); memo['z']=tuple(z)
        return P-bb[0]*y2-bb[1]*yp-l-S
    r=minimize(D,b0 if b0 is not None else [2*y2/c,2*yp/(1-c)],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-10,maxiter=400))
    l,z,M,pib=ell2_star(G,r.x[0],r.x[1],c,p)
    return dict(e=e,Sigma=S,D=r.fun,beta=r.x,ell=l,z=z,M=M,pibar=pib)

if __name__=='__main__':
    c=float(sys.argv[1]); p=int(sys.argv[2]); k=int(sys.argv[3]); es=[float(s) for s in sys.argv[4:]]
    print(f"# r3_local2 (component-field flips) c={c} p={p} k-RSB={k}",flush=True)
    for e in es:
        R=bound2(e,c,p,k)
        print(f"e={e:.6f} Sigma={R['Sigma']:.7f} D={R['D']:+.7f} beta=({R['beta'][0]:.4f},{R['beta'][1]:.4f}) ell={R['ell']:.7f} z=({R['z'][0]:.3f},{R['z'][1]:.3f},{R['z'][2]:.3f}) M={R['M']:.5f} pibar={R['pibar']:.5f}",flush=True)
