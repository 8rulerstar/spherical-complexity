"""A size-dependent direct dot-product guard for folded positive Gaussian quadrature."""
import numpy as np
from flint import arb as A
from certify import M
def step(data,count,radius,var,c,dx,sup,next_layer=None):
    lo,hi=data;wlo=np.array([max(0.,M.down((c*A(float(x))).exp())) for x in lo]);whi=np.array([M.up((c*A(float(x))).exp()) for x in hi])
    wlo[0]*=.5;whi[0]*=.5
    kl,kh=M.kernel_pair(c,var,dx,radius)
    p0,m0=M.dot_bounds(wlo,kl,radius,count);p1,m1=M.dot_bounds(whi,kh,radius,count)
    nterms=len(kl);guard=A(8)*(nterms+10)*A(2)**(-53)
    assert 0<guard<A('1e-9') and nterms<100000 and len(wlo)<1000000 and max(whi)<1e9 and max(kh)<1e9
    assert radius*dx>c*var+10*var.sqrt()
    right=2*(c*sup).exp()*(A(10)/A(2).sqrt()).erfc()
    quad=dx**2/(4*var)
    if next_layer is not None:
        w,cc=next_layer;h=w.sqrt()/(2*(1+cc*w.sqrt()))
        re=2*(h*h/(2*var)+(c/cc)*h*h/(2*w)).exp()/((2*A.pi()*h/dx).exp()-1)
        quad=min(quad.upper(),re.upper())
    assert quad<A('.001')
    low=[];high=[]
    for j in range(count+1):
        flip=(-2*c*j*dx).exp()
        vl=(A(float(p0[j]))+A(float(m0[j]))*flip)*(1-guard)-A('1e-275')
        vh=(A(float(p1[j]))+A(float(m1[j]))*flip)*(1+guard)+A('1e-275')+right
        assert vl>0
        low.append(M.down(c*var/2+(vl/(1+quad)).log()/c))
        high.append(M.up(c*var/2+(vh/(1-quad)).log()/c))
    return (np.asarray(low),np.asarray(high)),sup+c*var/2+var.sqrt()
