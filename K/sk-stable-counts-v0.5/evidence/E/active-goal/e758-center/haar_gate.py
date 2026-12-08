"""Gaussian-frame cost and Haar cost of a scalar monitor at fixed row law."""
from dataclasses import dataclass
from math import log, sqrt
import numpy as np
from scipy.optimize import brentq, minimize_scalar


@dataclass(frozen=True)
class Gate:
    q: float
    x: float
    y: float
    m: float
    v: float
    a: float
    t: float

    @property
    def d(self):
        return ((self.m-self.a)*self.x + sqrt(self.v)*(self.y-self.q))/sqrt(self.t)

    def components(self):
        sign = np.array([1., -1.]); q, x, y = self.q, self.x, self.y
        alpha = sign*x/np.sqrt(1+sign*q)
        r = 1+sign*y-alpha**2
        D = sign*x*sqrt(self.v)/(1+sign*q)
        offset = alpha**2*(self.m+D)+2*D*r
        return sign, r, offset

    @property
    def gram(self):
        q, x, y = self.q, self.x, self.y
        return np.array([[1.,q,0.,x],[q,1.,x,0.],[0.,x,1.,y],[x,0.,y,1.]])

    def projection(self, k):
        c = np.array([0., self.d, 0., k]); coeff = np.linalg.solve(self.gram,c)
        return coeff, 1-c@coeff

    def raw(self,k):
        """Positive conditional cost, minimizing analytically over the final cross Gram."""
        sign, r, offset = self.components(); coeff, sigma2 = self.projection(k)
        if min(r) <= 0 or sigma2 <= 0:
            return np.inf, np.nan
        fixed = self.a+sign*(sqrt(self.v)*self.x+self.a*self.y+sqrt(self.t)*k)
        h = (fixed-offset)/r
        target = 2*self.t*sigma2
        def residual(u): return np.sum(r/(1+u*r))-target
        hi = 1.
        while residual(hi)>0: hi *= 2
        lo = np.nextafter(-1/max(r),np.inf)
        multiplier = brentq(residual,lo,hi)
        rad = 1/(1+multiplier*r)
        parity_gram = np.array([[1+self.q,self.x],[self.x,1+self.y]])
        c = np.array([self.d,k]); projected = c@np.linalg.solve(parity_gram,c)
        last_cross = rad[0]*r[0]/self.t + projected-1
        return np.sum(h*h/4+(rad-1-np.log(rad))/2), last_cross

    def linear_cost(self,k,b,gram):
        """Haar debit for E[F(U)K]=0, F can be a finite vector of functions.

        b = E[f F^T], gram = E[F F^T] in the physical tag gauge.
        """
        coeff, sigma2 = self.projection(k)
        if sigma2<=0: return np.inf
        b = np.asarray(b).reshape(4,-1); gram = np.atleast_2d(gram)
        m = coeff@b
        projected = gram-b.T@np.linalg.solve(self.gram,b)
        denom = np.linalg.pinv(projected,hermitian=True,rcond=1e-12)
        if np.max(np.abs(projected@denom@m-m))>1e-8: return np.inf
        u = m@denom@m/sigma2
        return -np.log1p(-max(0.,u))/2 if u<1 else np.inf


def run():
    import sys
    from pathlib import Path
    pth=Path(__file__).resolve().parent.parent; sys.path.insert(0,str(pth/'e758-frame'))
    import screen
    u,p,prob,x,y=screen.raw(); q=.97
    g=Gate(q,x,y,1.516,.544702,-.125739,.99); weights=np.array([(1+q)/2,(1-q)/2])
    # Directional dependence is explicit. Each monitor is a bounded function on this field support.
    monitor=np.loadtxt(pth/'e758-frame'/'monitor-512.txt')[:,None]
    funcs=np.column_stack((monitor,u**2,u**3,u**4))
    b=np.zeros((4,funcs.shape[1]))
    for s,w,probability in zip([1,-1],weights,prob):
        rows=probability.sum(1); signed_v=probability@u
        b+=w*np.array([rows,s*rows,u*rows,s*signed_v])@funcs
    gram=funcs.T@(p[:,None]*funcs)
    def raw(k):return g.raw(k)[0]
    def penalized(k):return raw(k)+g.linear_cost(k,b,gram)
    zero=minimize_scalar(raw,bounds=(-.10,.10),method='bounded',options={'xatol':2e-13})
    enhanced=minimize_scalar(penalized,bounds=(-.10,.10),method='bounded',options={'xatol':2e-13})
    sign,r,diag=g.components();total,_,_,_=screen.full.pair.gate(q,x,y,g.m,g.v,g.a,g.t)
    expected=g.a*g.a/2+g.t-1-log(g.t)-total
    assert abs(expected-zero.fun)<2e-9
    assert 5e-5<enhanced.fun-zero.fun<.0001
    assert abs(g.d)>.002
    altered=Gate(q,x,q-(g.m-g.a)*x/sqrt(g.v),g.m,g.v,g.a,g.t)
    assert abs(altered.d)<1e-12
    assert max(abs(z) for z in altered.projection(0)[0])<1e-10
    print('q, x, y, d',q,x,y,g.d)
    print('independent dual raw cost',expected,'primal min',zero.fun,'k',zero.x,'l',g.raw(zero.x)[1])
    print('scalar tag monitor set: optimized k',enhanced.x,'l',g.raw(enhanced.x)[1],'penalty increment',enhanced.fun-zero.fun)
    print('altered signed cross law forces d',altered.d,'and angular cost at k=0',altered.linear_cost(0,np.zeros((4,1)),1.))


if __name__=='__main__': run()
