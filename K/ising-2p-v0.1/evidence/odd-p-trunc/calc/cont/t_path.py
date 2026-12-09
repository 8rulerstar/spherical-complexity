import numpy as np, m3, iv, pair
from iv import IV
from m3 import model
from scipy.special import ndtr
c,p=0.9,3
SQ=np.sqrt(1.05)
def e_of_tau(t):
    d=model.tau_quantities(IV(np.array([t]))); return float(d['e'].mid()[0])
def tau_of_e(e):
    lo,hi=-1.0,3.0
    for _ in range(60):
        mid=0.5*(lo+hi)
        if e_of_tau(mid)<e: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
for e in (0.68,0.681343732):
    t=tau_of_e(e); T=IV(np.array([t]))
    d,z0,z1,m0,m1,D1=model.path_coeffs(T)
    P0,v0,_=pair.Psi(0.0,e,c,p); pr=pair.PairProblem(0,e,c,p); Z0=np.linalg.solve(pr.Lc.T,v0[:4])
    out={}
    for h in (1e-3,-1e-3,2e-3,-2e-3):
        P,v,_=pair.Psi(h,e,c,p,v0=v0); pr=pair.PairProblem(h,e,c,p); out[h]=(np.linalg.solve(pr.Lc.T,v[:4]),v[4:],P)
    zd=(out[1e-3][0]-out[-1e-3][0])/2e-3; md=(out[1e-3][1]-out[-1e-3][1])/2e-3
    z2=(out[1e-3][0]+out[-1e-3][0]-2*Z0)/(2e-6); m2=(out[1e-3][1]+out[-1e-3][1]-2*v0[4:])/(2e-6)
    print("e",e,"tau",t,"D",d['D'].mid(),"kappa",d['kappa'].mid(),"Sig",d['Sig'].mid(),"2Sig-P0",2*d['Sig'].mid()-P0)
    print(" z0",[float(x.mid()[0]) for x in z0],Z0)
    print(" z1",[float(x.mid()[0]) for x in z1],zd)
    print(" m0",[float(x.mid()[0]) for x in m0],v0[4:])
    print(" m1",[float(x.mid()[0]) for x in m1],md)
    print(" z2",z2," m2",m2)
    # Psi''' via finite differences
    hs=[0.01,0.02]
    for h in hs:
        Pp,_,_=pair.Psi(h,e,c,p,v0=v0); Pm,_,_=pair.Psi(-h,e,c,p,v0=v0)
        print(" h",h,"(P(h)+P(-h)-2P0)/h^2/2",(Pp+Pm-2*P0)/h**2/2,"kD/2",d['kappa'].mid()*d['D'].mid()/2,"(P(h)-P(-h))/2/h^3",(Pp-Pm)/2/h**3)
