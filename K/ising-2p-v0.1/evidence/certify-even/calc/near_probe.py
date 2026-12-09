import os,sys,time
sys.path.insert(0,__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))+'/second-moment/calc')
sys.path.insert(0,__import__('os').path.normpath(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../..'))+'/annealed/calc')
import numpy as np, iv, model, pair, core
from iv import IV
from jet import Jet
c,p=0.9,4
def tau_of_e(e):
    y2=float(core.opt_y2(e,c,p)[0]); R=2*y2+p*(e-y2); u=R/np.sqrt(1.1); _,l,mm=core.J_full(u); return float(l-(mm-u))
def second_order(e,h=0.02):
    P0,v0,_=pair.Psi(0.0,e,c,p); out=[]
    for q in (h,-h):
        P,v,_=pair.Psi(q,e,c,p,v0=v0); pr=pair.PairProblem(q,e,c,p); out.append((np.linalg.solve(pr.Lc.T,v[:4]),v[4:]))
    pr=pair.PairProblem(0,e,c,p); z0=np.linalg.solve(pr.Lc.T,v0[:4])
    z2=(out[0][0]+out[1][0]-2*z0)/(2*h*h); m2=(out[0][1]+out[1][1]-2*v0[4:])/(2*h*h)
    return z2,m2
for e in [0.2097,0.3,0.5,0.65,0.6754]:
    tau=tau_of_e(e); z2,m2=second_order(e); print("e",e,"z2",np.round(z2,5),"m2",np.round(m2,5))
    for tw in [0.0,1e-3]:
        T=IV(tau-tw/2,tau+tw/2) if tw>0 else IV(tau)
        d,z0,z1,m0,m1,D1=model.path_coeffs(T)
        for (qa,qb) in [(0,0),(0,0.05),(0.05,0.1),(0.1,0.2),(0.2,0.3)]:
            Q=Jet.var(0,IV(qa,qb),1,4)
            zeta=[z0[i]+Q*z1[i]+Q.sqr()*float(z2.mean()) for i in range(4)]; mu=[m0[i]+Q*m1[i]+Q.sqr()*float(m2.mean()) for i in range(4)]
            t0=time.time(); U=model.pair_upper(Q,d['e'],zeta,mu)
            print(f"   tw={tw} X=[{qa},{qb}] U4=[{float(U.c[4].lo):+.5f},{float(U.c[4].hi):+.5f}]  U2(0..)=[{float(U.c[2].lo):+.4e},{float(U.c[2].hi):+.4e}] kD/2={float((d['kappa']*d['D']).mid())/2:+.4e} ({time.time()-t0:.2f}s)")
