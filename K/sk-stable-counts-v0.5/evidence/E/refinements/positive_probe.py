"""[수치만] Locate useful positive margin four-moment families at depth .75."""
import numpy as np
from scipy.optimize import minimize_scalar
from polynomial import *
import rescue
def test(b,slack,q,d=2.3,h=1.82,k=.00144):
    e=.75;l,g,J,M=rescue.one(e,b,slack)
    zz,dual,_=rescue.solve(e,b,M,q,[e,e,l,g])
    weighted=np.array([(1+q)/2,(1-q)/2])
    A=1-2*g;mu=(e+l)/A
    base=truncated(mu-b,1/math.sqrt(A),d,4);base/=base[0]
    y0=base[4]-2*h*base[2]+h*h
    mm=[raw(a-b,r,zz[2]+2*b*zz[3],zz[3],d) for a,r in zip(zz,(q,-q))]
    y=np.array([m[4]-2*h*m[2]+h*h for m in mm])
    k2=np.array([m[8]-4*h*m[6]+6*h*h*m[4]-4*h**3*m[2]+h**4 for m in mm])
    vr=np.array([m[2]-m[1]**2 for m in mm])
    correction=2*k*(y0-weighted@y)+2*k*k*(weighted@k2)+4*k*k*sum(vr*k2/(1-2*k*y)**2)
    return J,dual-2*J,correction,dual-2*J+correction
if __name__=='__main__':
    for b in [.085,.087,.088,.089,.09,.091,.092]:
        q=minimize_scalar(lambda q:-test(b,0,q)[-1],bounds=(.70,.85),method='bounded').x
        print(b,q,test(b,0,q))
