"""Sharper bound in slice coordinates (Appendix B).
W_k(mv+tw) = m^k h_k + m^{k-1} t <g_k,w> + R_k, R_k independent of (h_k,g_k)."""
import numpy as np
from scipy.optimize import minimize
from spiked import Phi,expo
from field import expo_field
def Ck(k,m):
    t=np.sqrt(1-m*m); return np.array([[1-m**(2*k)-k*m**(2*k-2)*t*t,-k*(k-1)*m**(2*k-3)*t**3],[0,k-k*k*m**(2*k-2)*t*t-k*(m**k-(k-1)*m**(k-2)*t*t)**2]])
def slice_expo(m,K,beta,sig,E):
    """K degrees (max>=3), sig dict degree->strength; standardised residual coordinates."""
    t=np.sqrt(1-m*m); S=sum(r*m**k for k,r in sig.items()); dS=sum(k*r*m**(k-1) for k,r in sig.items())
    B=sum(k*(k-1)*b for k,b in zip(K,beta)); Am=sum(k*b*(1-m**(2*k-2)) for k,b in zip(K,beta)); n=len(K)
    L=[]
    for k,b in zip(K,beta):
        if k==2: L.append(np.sqrt(b)*np.array([[t*t,0],[-2*m*t,0]]))
        else:
            C=Ck(k,m); C[1,0]=C[0,1]; L.append(np.sqrt(b)*np.linalg.cholesky(C))
    fy=np.array([m**(k-1)*t*np.sqrt(k*b) for k,b in zip(K,beta)]); fz=np.array([((k-1)*m**(k-2)*t*t-m**k)*np.sqrt(k*b) for k,b in zip(K,beta)])
    # unknowns: alpha (n), xi (2n); two linear constraints
    Mx=np.zeros((2,3*n)); Mx[0,:n]=fy; Mx[1,:n]=fz; My=np.zeros((n,3*n))
    for i in range(n): Mx[:,n+2*i:n+2*i+2]=L[i]; My[i,i]=fy[i]; My[i,n+2*i:n+2*i+2]=L[i][0]
    x0=np.linalg.pinv(Mx)@np.array([E-S,-dS*t]); Nl=np.linalg.svd(Mx)[2][2:].T
    q=np.array([m**(k-1)*np.sqrt(k*b) for k,b in zip(K,beta)])
    def F(c):
        x=x0+Nl@c; al=x[:n]; s=al@al
        if s>=1-1e-12: return -1e3*(1+s)
        return .5*np.log(np.e*B*(1-m*m)*(1-s)/Am)+Phi((np.array(K)@(My@x)+m*dS)/np.sqrt(B))-(q@q-(q@al)**2)/(2*Am)-.5*x[n:]@x[n:]
    rng=np.random.default_rng(0); d=Nl.shape[1]
    return -min(minimize(lambda c:-F(c),c0,method='BFGS').fun for c0 in [np.zeros(d)]+[rng.normal(0,.4,d) for _ in range(8)])
if __name__=='__main__':
    # Monte Carlo check of C_k
    rng=np.random.default_rng(3); m=.6; t=.8
    for k in (3,4):
        from math import comb
        ph=np.arccos(m); X=0
        # component j has coefficient sqrt(C(k,j)) cos^(k-j) sin^j
        a=np.array([np.sqrt(comb(k,j))*np.cos(ph)**(k-j)*np.sin(ph)**j for j in range(2,k+1)]); h=1e-6
        ap=np.array([np.sqrt(comb(k,j))*(np.cos(ph-h)**(k-j)*np.sin(ph-h)**j-np.cos(ph+h)**(k-j)*np.sin(ph+h)**j)/(2*h) for j in range(2,k+1)])
        print('C_k',k,Ck(k,m).round(6).tolist(),[[a@a,a@ap],[0,ap@ap]])
    print('slice vs field.py vs pinned vs annealed')
    for K,b,sig,c,p,r2,rp in [((3,),(1.,),{3:1.5},0,3,0,1.5),((2,3),(.7,.3),{2:.4,3:.4},.7,3,.4,.4),((2,4),(.5,.5),{2:.5,4:1.},.5,4,.5,1.)]:
        for m,E in [(.35,.4),(.5,.4),(.5,1.2),(.6,.6)]:
            print(K,m,E,*['%.6f'%v for v in (slice_expo(m,K,b,sig,E),expo_field(m,c,p,r2,rp,E)[0],expo(m,c,p,r2,rp,E,pinned=True)[0],expo(m,c,p,r2,rp,E)[0])])
