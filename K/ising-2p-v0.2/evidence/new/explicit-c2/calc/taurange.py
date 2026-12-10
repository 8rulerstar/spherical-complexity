# tau-range of one c-box, shared by certnear_c.py and certfar_c.py.
# The c-box is cut into NSUB equal sub-intervals (interval c, point tau).  For every sub-interval s:
#   e(tL_s; c).hi <= E1  and  D(tH_s; c).lo > 0  for all c in s.
# Returned: tL=min_s tL_s, tH=max_s tH_s, EH=max_s e(tH_s; s).hi.
# Since e and D are increasing in tau (D'>0 is certified separately; e increasing: CE PROOF 5.1), for every c in the box:
#   e(tL;c) <= E1,  tau_t(c) < tH,  E_t(c) = e(tau_t(c);c) <= e(tH_s;c) <= EH.
import numpy as np, modelc as M
from iv import IV
def tau_range(clo,chi,E1,NSUB=64):
    c=np.linspace(clo,chi,NSUB+1); cl=c[:-1]; ch=c[1:]; cl[0]=clo; ch[-1]=chi
    def tq(t): M.set_c(IV(cl,ch)); return M.tau_quantities(IV(t))
    lo=np.full(NSUB,-3.0); hi=np.full(NSUB,3.0)
    assert np.all(tq(lo)['e'].hi<=E1)
    for _ in range(60):
        m=0.5*(lo+hi); ok=tq(m)['e'].hi<=E1; lo=np.where(ok,m,lo); hi=np.where(ok,hi,m)
    tLs=lo.copy(); lo=tLs.copy(); hi=np.full(NSUB,4.0)
    d=tq(hi)['D']; assert np.all(d.lo>0) and np.all(tq(lo)['D'].hi<0)
    for _ in range(60):
        m=0.5*(lo+hi); ok=tq(m)['D'].lo>0; hi=np.where(ok,m,hi); lo=np.where(ok,lo,m)
    tHs=hi
    assert np.all(tq(tHs)['D'].lo>0) and np.all(tq(tLs)['e'].hi<=E1)
    EH=float(np.max(tq(tHs)['e'].hi))
    return float(tLs.min()),float(tHs.max()),EH
