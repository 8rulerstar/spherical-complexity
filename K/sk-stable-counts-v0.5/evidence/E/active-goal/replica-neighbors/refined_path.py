"""Floating thermal upper with denser shape and independent mass-tilt check."""
from trials import *
from scipy.optimize import minimize
def trial(e,N):
    rows=list(csv.DictReader((D/'ground-ceiling'/f'trial-{N}.csv').open()))
    def par(z):
        B,Q,sc,shape,off=z
        cs=[];ts=[0.]
        for row in rows:
            l=float(row['q_left']);r=float(row['q_right'])
            if l<Q:
                cen=(l+min(r,Q))/2
                cs.append(float(row['gamma'])*(sc+shape*(cen-.65))+off);ts.append(min(Q,r))
        return B,np.array(ts),np.array(cs)
    def obj(z,den=48):
        B,qs,cs=par(z)
        if cs[0]<=0 or not np.all(np.diff(cs)>0) or cs[-1]>B:return 1.
        s=Trial(e,den,path=(B,qs,cs))
        return s.rec(0.,0.)+B*B*(1-qs[-1])**2/4-B*np.dot(cs,np.diff(qs**2))/4-B*e
    B,Q=({.760:(5.305,.943),.762:(7.417,.97),.763:(14.21,.9921)})[e]
    opt=minimize(obj,[B,Q,1.002,0.,0.],method='Powell',bounds=[(.85*B,1.15*B),(Q-.01,min(.999,Q+.01)),(.86,1.14),(-.32,.32),(-.025,.025)],options={'ftol':1e-12,'xtol':2e-5,'maxiter':15})
    print(e,N,opt.x,obj(opt.x,den=150),flush=True)
if __name__=='__main__':
    for e in [.760,.762,.763]:trial(e,22)
