"""Independent finite-dimensional tensor regression and edge-cost checks."""
from fractions import Fraction as F
from itertools import permutations
from math import comb
import numpy as np
from flint import arb, ctx
from scipy.linalg import null_space

ctx.prec = 190
def coeff():
    g=(arb(7)/20).sqrt()
    b,s,B=arb(3)/10,arb(9)/16,arb(52)/5
    A,h=arb(16)/5,4*g
    slope=(2*g*B-6*b*h)/(B-b*h*h)
    contact=(2-s)/slope
    signal=contact+g*(2-s)-4*g
    value=signal**2/(2*b)*(slope/s**2)**6
    exact=F(3515455642586316800000,1949228835131923263747)
    assert value.contains(arb(exact.numerator)/exact.denominator) or (value-arb(exact.numerator)/exact.denominator).contains(0)
    def passes(threshold): return value>arb(threshold)
    assert passes("1.80351099841409422") and not passes("1.80351099841409424")
    assert value < arb("1.80351099841409424")
    print("Sixth coefficient",value.str(32),"; strengthened lower endpoint rejected.")

def sym(*vs):
    # Summing distinct slot placements avoids factorial numerical loss.
    out=np.zeros((len(vs[0]),)*len(vs))
    orderings=set(permutations(range(len(vs))))
    for order in orderings:
        row=vs[order[0]]
        for j in order[1:]: row=np.multiply.outer(row,vs[j])
        out+=row
    return out.ravel()/len(orderings)

def tensor_test():
    p,b=6,.3
    g=(.7/2)**.5
    M=np.diag([1.995,1.999,-.4,.7])
    E=1.563
    u=np.array([.10,.15,.5,(1-.10**2-.15**2-.5**2)**.5])
    tang=null_space(u[None,:]).T
    jet=np.stack([sym(*(p*[u]))]+[np.sqrt(p)*sym(*((p-1)*[u]+[v])) for v in tang])
    V=np.zeros((4,)*p,dtype=bool)
    V[(slice(0,2),)*p]=True
    V=V.ravel()
    assert np.allclose(jet@jet.T,np.eye(4),atol=2e-12)
    quad=u@M@u
    L=-2*g*(M@u-quad*u)
    z=np.r_[(E-g*quad)/np.sqrt(b),tang@L/np.sqrt(p*b)]
    D=jet[:,V]@jet[:,V].T
    m=u[:2]@u[:2]
    ve=u[:2]/np.sqrt(m)
    xv=ve@M[:2,:2]@ve
    exact=m**p/b*((E+g*quad-2*g*xv)**2+4*g*g/p*np.linalg.norm((M[:2,:2]-xv*np.eye(2))@ve)**2)
    cost=z@D@z
    assert abs(exact-cost)<1e-18 and exact>0
    zero_var=m**p/b*(E+g*quad-2*g*xv)**2
    assert cost-zero_var>1e-17, (cost,zero_var)
    j2=[]
    for i,v in enumerate(tang):
        for j in range(i+1):
            fac=np.sqrt(comb(p,2)*(1 if i==j else 2))
            j2.append(fac*sym(*((p-2)*[u]+[v,tang[j]])))
    j2=np.stack(j2)
    assert np.allclose(j2@j2.T,np.eye(len(j2)),atol=2e-12)
    k=jet[:,~V]; h=j2[:,~V]
    conditional=h@h.T-(h@k.T)@np.linalg.solve(k@k.T,k@h.T)
    noise=np.linalg.eigvalsh(conditional)
    assert noise[0]>.5 and noise[0]<1-1e-7
    print("Finite tensor cost, omitted variance, Hessian covariance floor",format(cost,'.12g'),format(cost-zero_var,'.9g'),format(noise[0],'.10f'))
    print("Direct scalar-only cost and a full GOE floor of 1 both rejected.")

if __name__=="__main__":
    coeff()
    tensor_test()
