# Point-tau version of kTM.py's TM: check computed a0-2Sigma, a1, a2 vs analytic -1/2 d B (thin tau boxes).
import sys
sys.argv=['x','0.68132','1e-6','0.003','6']
exec(open('kTM_head.py').read())
from cf3_helpers import tau_of_e
for e in (0.6805,0.68132,0.6813407318):
    t=tau_of_e(e); T=IV(np.array([t]),np.array([t]))
    d,z0,z1,m0,m1,D1=model.path_coeffs(T)
    q=TM.var(NORD,QQ,(1,))
    zeta=[q*z1[i]+z0[i] for i in range(4)]; mu=[q*m1[i]+m0[i] for i in range(4)]
    U0,parts=model.pair_upper(q,d['e'],zeta,mu,want_parts=True); t0=parts['t']
    k0=2.0-d['ybar']; x=q*A0
    fp=x.sqr()*0.5*(x+1.0).recip(); flow=x*x.sqr()*(1.0/6.0)-x.sqr().sqr()*0.125
    tau=x.sqr()*k0.sqr().recip(); beta=fp*k0.recip(); gam=-(fp*(x+1.0)*k0.recip())+tau*k0*2.0; c0=flow-x.sqr()
    U,ok=UB(q,d['e'],t0,mu,beta,gam,tau,c0)
    S2=2*pair.Sigma(float(d['e'].mid()[0]),c,p)
    an=-0.5*(-d['D'].mid()[0])*(d['kappa'].mid()[0]-A0*A0/k0.mid()[0])
    print(f"e={e} a0-2S in [{U.a[0].lo[0]-S2:+.2e},{U.a[0].hi[0]-S2:+.2e}] a1 in [{U.a[1].lo[0]:+.2e},{U.a[1].hi[0]:+.2e}] a2 in [{U.a[2].lo[0]:+.10e},{U.a[2].hi[0]:+.10e}] analytic {an:+.10e} a3 [{U.a[3].lo[0]:+.6f},{U.a[3].hi[0]:+.6f}] ok={ok}",flush=True)
