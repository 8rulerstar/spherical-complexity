"""Finite temperature due to a saturated scalar path, independent of the added stable-state flip."""
from trials import *
from scipy.optimize import minimize
data=list(csv.DictReader((D/'ground-ceiling'/'trial-16.csv').open()))
def path(params,e):
    B,scale,Q=params
    cs=[];ts=[0.]
    for row in data:
        if float(row['q_left'])<Q:
            cs.append(float(row['gamma'])*scale);ts.append(min(Q,float(row['q_right'])))
    return B,np.array(ts),np.array(cs)
def scan(e):
    def obj(x,details=False,den=64):
        B,qs,cs=path(x,e)
        if max(cs)>B or cs[0]<=0 or qs[-1]>1:return 100.
        S=Trial(e,den=den,path=(B,qs,cs))
        val=S.rec(0.,0.)+B*B*(1-qs[-1])**2/4-B*np.dot(cs,np.diff(qs**2))/4-B*e
        return val
    Be,qs,cs=read(e)
    sol=minimize(obj,[Be,1.,qs[-1]],method='Nelder-Mead',bounds=[(3,20),(.65,1.6),(.88,.997)],options={'xatol':2e-7,'fatol':1e-13,'maxiter':170})
    print(e,sol.x,sol.fun,obj(sol.x,den=220),flush=True)
if __name__=='__main__':
    for e in [.760,.762]:scan(e)
