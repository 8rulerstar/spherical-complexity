"""Stationary finite-step KDK actions. Numeric, separate from the counting bounds."""
import csv
import sys
from pathlib import Path
from flint import arb as B, arb_mat, ctx

ctx.prec=320
root=Path(__file__).resolve().parent
A,B2,b,d=B(16)/5,B(52)/5,B(3)/10,B(7)/5

def action(E,q,m):
    k=len(q)
    q=[B(0),*q]
    f=[d*u+6*b*u**5 for u in q]
    mass=[v-u for u,v in zip([0,*m],[*m,1])]
    n=k+2
    K=arb_mat(n,n)
    K[0,0]=1-sum(w*(d*u*u/2+b*u**6) for w,u in zip(mass,q))
    K[0,1]=K[1,0]=A
    K[1,1]=-B2  # eliminate the free radial mark on the determinant bulk
    for j in range(1,k+1):
        K[0,j+1]=K[j+1,0]=-mass[j]*f[j]
        K[j+1,j+1]=-mass[j]*(d+30*b*q[j]**4)
    c,fp=1-q[-1],A-f[-1]
    r=[B(0)]*n
    r[1],r[-1]=B(1),B(-1)
    jump=[1/x for x in m]+[B(1)]
    weights=[jump[0]]+[jump[i]-jump[i-1] for i in range(1,k+1)]
    ld=B(0)
    for j in reversed(range(k+1)):
        w=weights[j]
        ld+=w*(c/fp).log()
        K+=arb_mat(n,1,r)*arb_mat(1,n,r)*(w*fp/c)
        if j:
            t=m[j-1]
            c+=t*(q[j]-q[j-1])
            fp+=t*(f[j]-f[j-1])
            r[j+1]+=t
            if j>1: r[j]-=t
    lift=K.solve(arb_mat(n,1,[E]+[B(0)]*(n-1)))
    mu=2*B2*lift[1,0]
    assert mu>0 and mu<2*B2.sqrt()
    return ((B2.log()+ld-E*lift[0,0])/2).mid()

def calc(E,z):
    k=len(z)//2
    return action(E,z[:k],z[k:])

def jet(E,z,hessian):
    h=B('1e-17')
    n=len(z)
    def shift(*args):
        v=z.copy()
        for i,t in args: v[i]+=h*t
        return calc(E,v)
    val=calc(E,z)
    g=[]; H=arb_mat(n,n)
    for i in range(n):
        l,r=shift((i,-1)),shift((i,1))
        g.append(((r-l)/(2*h)).mid())
        if hessian:
            H[i,i]=((r+l-2*val)/h**2).mid()
            for j in range(i):
                H[i,j]=H[j,i]=((shift((i,1),(j,1))+shift((i,-1),(j,-1))
                                -shift((i,1),(j,-1))-shift((i,-1),(j,1)))/(4*h*h)).mid()
    return val,g,H

def valid(z):
    k=len(z)//2
    return all(a<b0 for arr in (z[:k],z[k:]) for a,b0 in zip([B(0)]+arr,arr+[B(1)]))

def solve(E,z):
    n=len(z)
    for it in range(50):
        val,g,H=jet(E,z,True)
        err=max(abs(t) for t in g)
        if err<B('1e-27'): return val,z,err
        step=H.solve(arb_mat(n,1,g))
        v=[(z[i]-step[i,0]).mid() for i in range(n)]
        if not valid(v): raise ValueError('Newton iteration left the ordered sector.')
        z=v
    raise ValueError(('iteration limit',list(map(float,z)),float(err)))

def fmt(x,n=22): return x.mid().str(n,radius=False)
def hints(E,k):
    # Specific warm starts from the small-overlap shapes; trust only the
    # calculated stationarity residual and separated knots below.
    top,break_top={'1.60':(.108721,.009799),'1.63':(.174468,.058948),'1.66':(.237956,.182193)}[E]
    if k==1: return [B(str(top)),B(str(break_top/5))]
    if k==4 and E=='1.66':
        return list(map(lambda v:B(str(v)),[.105,.159,.201,.2377,.0031,.032,.080,.144]))
    knots=[((i+1)/k)**.55 for i in range(k)]
    return [B(str(x*top)) for x in knots]+[B(str(break_top*((x+y)/2)**3)) for x,y in zip([0]+knots,knots)]
def run():
    import numpy as np
    sys.path.insert(0,str(root.parent/'O'))
    from physics_hierarchy import action as check_action
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['E','steps','stationary_action_numeric','max_score_numeric','overlap_knots','breakpoints'])
    for E in ['1.60','1.63','1.66']:
        for k in [1,2,3,4]:
            val,z,err=solve(B(E),hints(E,k))
            assert valid(z) and min([float(z[0])]+list(np.diff(list(map(float,z[:k])))))>.003
            assert min([float(z[k])]+list(np.diff(list(map(float,z[k:])))))>1e-7
            oracle=check_action(float(E),list(map(float,z[:k])),list(map(float,z[k:])))
            assert abs(float(val)-oracle)<4e-13
            writer.writerow([E,k,fmt(val),fmt(err,5),' '.join(fmt(x,12) for x in z[:k]),' '.join(fmt(x,12) for x in z[k:])])
            sys.stdout.flush()
if __name__=='__main__': run()
