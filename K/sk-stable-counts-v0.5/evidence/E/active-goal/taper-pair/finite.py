"""Direct orthogonalization versus a terminal formula for several signed atoms."""
from math import log, ceil
import numpy as np
from continuum import frame, budget, D


def jacobi(x, weights, n):
    weights = np.asarray(weights) / np.sum(weights)
    prev, cur = 0*x, np.ones_like(x)
    basis = [cur]
    bonds,diags=[],[]
    for k in range(n):
        a = (weights*cur*x)@cur
        residual=(x-a)*cur
        if k:
            residual-=np.sqrt(bonds[-1])*prev
        b=(weights*residual)@residual
        prev,cur=cur,residual/np.sqrt(b)
        basis.append(cur)
        diags.append(a)
        bonds.append(b)
    diags,bonds=np.asarray(diags),np.asarray(bonds)
    cost=np.sum(diags**2/4+(bonds-1-np.log(bonds))/2)
    return cost,np.asarray(basis),bonds


def compressed(nodes,weights,phi,b):
    kernel=phi[:-1].T@phi[:-1]
    H=np.linalg.solve(np.eye(len(weights))+np.asarray(weights)[:,None]*kernel,
                      np.diag(weights))
    u,f=phi[-2:]
    z=f@H@f
    t=u@H@f
    d=f-np.sqrt(b)*u
    linear=-d@H@d/2+np.sqrt(b)*((nodes-2)*u)@H@f/2
    quadratic=(b*t**2-2*b*(u@H@u)*z+z*z)/4
    if abs(z)<.001:
        remainder=sum((-1)**j*z**j/(2*j) for j in range(3,9))
    else:
        remainder=-(np.log1p(z)-z+z*z/2)/2
    return linear+quadratic+remainder


def taper_basis(length,s,energies):
    cells=ceil(length/s)
    pos=np.linspace(0,length,cells+1)
    shape=np.where(pos<=length/2,1/(1+pos),(length-pos)/(length/2)/(1+length/2))
    r,t=s*shape[:-1],s*shape[1:]
    a=-(r-t+r*t)/(2+t)
    b=1+a
    diags=np.r_[2-D,a]
    bonds=np.r_[D*(1+s),b]
    nodes=2-s*s*np.asarray(energies,dtype=float)
    phi=np.ones((len(diags)+1,len(nodes)))
    for j in range(len(diags)):
        phi[j+1]=(nodes-diags[j])*phi[j]
        if j:
            phi[j+1]-=np.sqrt(bonds[j-1])*phi[j-1]
        phi[j+1]/=np.sqrt(bonds[j])
    return nodes,phi,bonds[-1]


def check_random():
    rng=np.random.default_rng(4189)
    for n in (2,5,9):
        nodes=np.linspace(-1.9,2.1,45)
        mu=rng.random(45)+.1
        mu/=sum(mu)
        base,phi,b=jacobi(nodes,mu,n)
        weights=(rng.random(45)-.35)*mu/4
        for sign in (1,-1):
            trial=sign*weights
            target,*_=jacobi(nodes,mu+trial,n)
            direct=target-base-.5*log(1+sum(trial))
            projected=compressed(nodes,trial,phi,b[-1])
            assert abs(direct-projected)<2e-13
            wrong=compressed(nodes+0.2,trial,phi,b[-1])
            assert abs(direct-wrong)>1e-5
        print('degree',n,'two signed profiles match within 2e-13; shifted nodes rejected')


def check_taper():
    for length, energies, weights in [(2,(0,.2),(.21,.04)),(4,(0,-.1,.3),(.3,.005,-.055))]:
        data=frame(length,energies)
        target,margin=budget(data,weights)
        assert margin>.1 and target>0
        errors=[]
        for s in (.0125,.00625,.003125,.0015625):
            nodes,phi,b=taper_basis(length,s,energies)
            positive=compressed(nodes,s*np.asarray(weights),phi,b)
            negative=compressed(nodes,-s*np.asarray(weights),phi,b)
            cost=(positive+negative)/s**3
            errors.append(abs(cost-target))
            print('M',length,'s',s,'multi-atom channel cost/s^3',cost,'ODE',target)
        assert errors[-1]<errors[0]/4
        assert abs(cost-target)<.04*target
        assert abs(cost+target)>.04*target


if __name__=='__main__':
    check_random()
    check_taper()
