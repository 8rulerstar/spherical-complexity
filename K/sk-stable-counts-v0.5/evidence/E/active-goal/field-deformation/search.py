"""Numerical projected row-law directions and stationary pair checks at e=.758."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.special import roots_legendre, logsumexp
from scipy.linalg import null_space

here=Path(__file__).parent
sys.path.insert(0,str(here.parent/'e758-middle'))
import full

m=1.516
r=np.sqrt(.544702)
lo,hi=.0054,5.2504
a=-.122
tau=2-.544702/(2-m)-a-.0001
full.a=a
full.t=tau
slopes=np.array([.2628223101840736,-.0662724148545,.0555771,-.033772,.00923232,-.000894866])
edges=np.array([lo,.20,.38,.56,.76,.96,1.16,1.37,1.6,1.84,2.10,2.40,2.78,3.21,3.72,hi])


def grid(order):
    pt,wt=roots_legendre(order)
    width=np.diff(edges)
    x=(edges[:-1,None]+width[:,None]*(1+pt)/2).ravel()
    dx=(width[:,None]*wt/2).ravel()
    label=np.repeat(np.arange(len(edges)-1),order)
    u=(x-m)/r
    logden=-(x-m/2)**2/2+np.polynomial.polynomial.polyval((x-m)/.7,np.r_[0,slopes])
    w=dx*np.exp(logden-logsumexp(np.log(dx)+logden))
    controls=np.array([np.ones_like(x),u,u*u,logden])
    mat=np.array([np.bincount(label,weights=w*y) for y in controls])
    return x,u,w,label,mat


def points():
    data=np.loadtxt(here.parent/'e758-frame/branch--0.12-0.99-96.txt')
    return {float(row[0]):row[-2:] for row in data}


def solve(order):
    x,u,w,bins,M=grid(order)
    basis=null_space(M)
    assert np.max(abs(w@np.array([u,u*u-1]).T))<2e-9
    full.law=lambda *args:(w,u)
    initial=points()
    # Use interior RSB competitor and high-overlap competitor as separate targets.
    active=[.66,.69,.72,.94,.96,.97,.98]
    vec=[];baseline=[]
    for q in active:
        row=full.fit(q,initial[q],len(x),keep=True)
        baseline.append(row[0])
        vec.append(2*np.bincount(bins,weights=w*row[-2]))
    vec=np.array(vec)
    # Maximize worst affine-predicted correction, with a quadratic expenditure
    # controlled afterwards by exact single entropy. Never use these predictions as bounds.
    def propose(cap):
        U=np.vstack([np.c_[-vec@basis,np.ones(len(vec))],np.c_[basis,np.zeros(len(M[0]))],np.c_[-basis,np.zeros(len(M[0]))]])
        rhs=np.r_[-np.array(baseline),np.full(2*len(M[0]),cap)]
        sol=linprog(np.r_[np.zeros(basis.shape[1]),-1],A_ub=U,b_ub=rhs,bounds=(None,None),method='highs')
        assert sol.success
        g=basis@sol.x[:-1]
        assert np.max(abs(M@g))<1e-10
        return g
    for cap in [.008,.02,.04,.07]:
        g=propose(cap)
        nw=w*(1+g[bins]);full.law=lambda *args:(nw,u)
        assert abs(sum(nw)-1)<1e-12
        j=.00167852328+.7578**2-.758**2+((-.125739)**2-a*a)/4-(tau-1-np.log(tau))/2-nw@np.log1p(g[bins])
        print(order,'cap',cap,'J',j,'direction',np.round(g,5),flush=True)
        for q in [.012,.05,.1,.25,.5,.60,.66,.69,.72,.76,.8,.9,.94,.96,.97,.98,.99]:
            if q not in initial:continue
            try:
                sol=full.fit(q,initial[q],len(x))
                print(order,cap,q,*sol[:3],flush=True)
            except (ValueError,AssertionError,ArithmeticError) as ex:
                print(order,cap,q,'undecided',str(ex)[:60],flush=True)
    full.law=lambda *args:(w,u)


if __name__=='__main__':
    solve(int(sys.argv[1]) if len(sys.argv)>1 else 8)
