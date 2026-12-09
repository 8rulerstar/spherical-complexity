# Free-energy comparison bound (route B + C): for typical J,
#   Z(beta) >= sum over 2rho-separated Palm-good stable x of  sum_{y in B(x,rho N)} exp(beta.H(y)),
# and by the Gibbs variational principle with a product measure around x (flip prob pi(h_i(x))):
#   (1/N) log sum_{y in B} exp(beta.H(y)) >= beta.y(x) + ell,   ell = <H_b(pi)> + sum_k beta_k [ M^k y_k + xi_k'(M) Cov(m,h)/a - y_k ],
# where m_i = 1-2pi_i, M=<m>, Cov(m,h) empirical, a=xi'(1)  (Palm conditional mean of H_k(m) given (h,H_2,H_p)).
# Hence typical exponent <= P(beta) - beta.y* - ell*(beta) + penalty,  P = Parisi k-RSB upper bound.
import os,sys
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr, log_ndtr
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r3_parisi import core, F_up, LOG2, Sig_y

GL_X,GL_W=np.polynomial.legendre.leggauss(400)

def palm_fields(e,c,p):
    """Palm law of h at energy e: h = sqrt(a)(g-(m-u)), g~N(l,1) truncated to g>=m-u. Returns nodes,weights, y2,yp,a."""
    _,a,_=core.xis(c,p)
    y2=float(core.opt_y2(e,c,p)[0]); yp=e-y2; u=(2*y2+p*yp)/np.sqrt(a)
    J,l,mm=core.J_full(u); l=float(l); mm=float(mm)
    lo=mm-u; hi=max(lo,l)+12.0
    g=(hi-lo)/2*GL_X+(hi+lo)/2; w=(hi-lo)/2*GL_W*np.exp(-(g-l)**2/2)
    w=w/w.sum()
    h=np.sqrt(a)*(g-lo)
    return h,w,y2,yp,a

def Hb(pi):
    pi=np.clip(pi,1e-300,1-1e-16); return -(pi*np.log(pi)+(1-pi)*np.log1p(-pi))

def ell_of(AB,h,w,y2,yp,a,b2,bp,c,p):
    A,B=AB
    pi=ndtr(-2*(A+B*h))*0+1/(1+np.exp(np.clip(2*(A+B*h),-700,700)))   # m=tanh(A+Bh) -> pi=(1-m)/2
    m=1-2*pi
    M=(w*m).sum(); Cmh=(w*m*h).sum()-M*(w*h).sum()
    xi2p=c*M; xipp=(1-c)*p*M**(p-1)/2
    val=(w*Hb(pi)).sum()+b2*(M**2*y2+xi2p*Cmh/a-y2)+bp*(M**p*yp+xipp*Cmh/a-yp)
    return val,M,(w*pi).sum()

def ell_star(e,c,p,b2,bp,x0=(3.0,1.0)):
    h,w,y2,yp,a=palm_fields(e,c,p)
    best=None
    for s in [x0,(2.0,2.0),(4.0,0.5),(1.0,3.0),(6.0,0.0)]:
        r=minimize(lambda z:-ell_of(z,h,w,y2,yp,a,b2,bp,c,p)[0],s,method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-14,maxiter=3000))
        if best is None or r.fun<best.fun: best=r
    v,M,pibar=ell_of(best.x,h,w,y2,yp,a,b2,bp,c,p)
    return v,best.x,M,pibar

def bound(e,c,p,k=1,beta0=None):
    """min over (b2,bp) of P_up(b) - b.y* - ell*(b) - Sigma(e). Negative => typical < annealed (if penalty 0)."""
    h,w,y2,yp,a=palm_fields(e,c,p)
    S=float(core.Sigma(e,c,p))
    memo={}
    def D(bb):
        b2,bp=bb
        P,x=F_up(b2,bp,c,p,k,memo.get('x'))
        if x is not None: memo['x']=x
        l,AB,M,pib=ell_star(e,c,p,b2,bp,memo.get('AB',(3.0,1.0))); memo['AB']=tuple(AB)
        return P-b2*y2-bp*yp-l-S
    b0=beta0 if beta0 is not None else [2*y2/c,2*yp/(1-c)]
    r=minimize(D,b0,method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-10,maxiter=400))
    b2,bp=r.x
    P,x=F_up(b2,bp,c,p,k)
    l,AB,M,pib=ell_star(e,c,p,b2,bp)
    return dict(e=e,Sigma=S,y2=y2,yp=yp,D=r.fun,beta=(b2,bp),P=P,ell=l,AB=tuple(AB),M=M,pibar=pib)

if __name__=='__main__':
    c=float(sys.argv[1]); p=int(sys.argv[2]); k=int(sys.argv[3]); es=[float(s) for s in sys.argv[4:]]
    print(f"# c={c} p={p} k-RSB={k}. D=min_beta[P_up-beta.y*-ell*-Sigma]; D<0 => typical<annealed (needs separation penalty=0)",flush=True)
    for e in es:
        R=bound(e,c,p,k)
        print(f"e={e:.6f} Sigma={R['Sigma']:.7f} D={R['D']:+.7f} beta=({R['beta'][0]:.4f},{R['beta'][1]:.4f}) P={R['P']:.7f} ell={R['ell']:.7f} AB=({R['AB'][0]:.4f},{R['AB'][1]:.4f}) M={R['M']:.5f} pibar={R['pibar']:.5f}",flush=True)
