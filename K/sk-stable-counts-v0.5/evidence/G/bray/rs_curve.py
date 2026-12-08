"""Physical RS saddle for unsigned hard SK local minima. Run from this directory."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import log_ndtr, roots_hermitenorm

EC = .6721329758808
LOG2PI = np.log(2*np.pi)
def annealed(e):
    def mills(x):
        return np.exp(-.5*(x*x+LOG2PI)-log_ndtr(x))
    u = brentq(lambda x:x+mills(x)-2*e, -1, 3,xtol=1e-15)
    return u, np.log(2)+log_ndtr(u)+mills(u)**2/2-e**2


class PhysicalRS:
    def __init__(self, order):
        nodes, weights = roots_hermitenorm(order)
        self.xx=nodes[:,None]
        self.zz=nodes[None,:]
        self.weights=weights[:,None]*weights[None,:]/(2*np.pi)
    def evaluate(self, p, e):
        q, k, c, theta = p
        a = q*k
        ell = c*q**1.5
        w = q*k*k+ell**2
        t = e+q*a
        var = 1-q
        g2 = np.sqrt(q)*self.xx
        g1 = k*g2+ell*self.zz
        H = []
        prob = []
        mu=[]
        for S in (1,-1):
            offset = t-a+S*g2
            x=(offset+var*theta)/np.sqrt(var)
            log_phi = log_ndtr(x)
            H.append(S*g1+theta*offset+var*theta*theta/2+log_phi)
            mu.append(theta+np.exp(-.5*(x*x+LOG2PI)-log_phi)/np.sqrt(var))
        lognorm = np.logaddexp(H[0],H[1])
        P = np.exp(H[0]-lognorm)
        Q = np.exp(H[1]-lognorm)
        M = P-Q
        Z = P*mu[0]+Q*mu[1]
        N = P*mu[0]-Q*mu[1]
        residual = N-k*M
        avg = lambda X: (self.weights*X).sum()
        equations = np.array([(avg(M*M)-q)/q**2, avg(M*residual)/q,
                              avg(residual**2)/q**3-c*c, avg(Z)-t])
        energy_residual = avg(t-a+g2*M+var*Z)-2*e
        sigma = -2*theta*e-t*t/2+((q-1)*w+a*a)/2+avg(lognorm)
        return equations, sigma, energy_residual
    def solve(self,e,guess):
        ans=least_squares(lambda p:self.evaluate(p,e)[0],guess,
                          bounds=([1e-7,-2,.0001,-1],[.98,3,1.8,2]),
                          xtol=8e-15,ftol=8e-15,gtol=8e-15,max_nfev=400)
        eq, sigma, denergy = self.evaluate(ans.x,e)
        assert abs(eq).max()<3e-9 and abs(denergy)<2e-4,(e,ans.x,eq,denergy)
        return ans.x, sigma


def main():
    energies=[.6725,.673,.674,.675,.68,.69,.70,.71,.72,.73,.74,.745,.75,.752,.754,.755,.756,.757,.7575,.7578,.76,.7632,.764,.765,.766,.767,.768,.77]
    all_results=[]
    # Two quadrature resolutions are a convergence check. A separate finite-n
    # combinatorial calculation checks the Landau coefficient in landau.py.
    for order in (112,184,256):
        model=PhysicalRS(order)
        results={}
        for e in energies:
            u,ann=annealed(e)
            if not results:
                guess=[(e-EC)*6,.328,.16,u-e]
            else:
                last,_,_,_=results[last_e]
                guess=last.copy()
                guess[0]=min(.94,guess[0]*(e-EC)/(last_e-EC))
            p,rate=model.solve(e,guess)
            results[e]=p,rate,ann,(ann-rate)/(e-EC)**3
            last_e=e
        all_results.append(results)
    out=Path(__file__).with_name("rs-curve.csv")
    with out.open("w") as f:
        writer=csv.writer(f)
        writer.writerow(("e","sigma_RS_hardspin","Sigma_annealed","deficit_over_delta3","q","k","c","theta","quadrature_difference_256_184"))
        for e in energies:
            p,val,ann,ratio=all_results[-1][e]
            diff=abs(val-all_results[-2][e][1])
            writer.writerow([format(t,".16g") for t in [e,val,ann,ratio,*p,diff]])
            print(f"{e:.5f} {val:.13f} {(ann-val):.10g} {ratio:.8f} {p[0]:.8f} {diff:.3g}")
    worst=max(abs(all_results[-1][e][1]-all_results[-2][e][1]) for e in energies)
    assert worst < 2e-7,worst
    assert 13.9 < all_results[-1][energies[0]][3]<14.9
    assert all_results[-1][.76][1]>0


if __name__=="__main__":
    main()
