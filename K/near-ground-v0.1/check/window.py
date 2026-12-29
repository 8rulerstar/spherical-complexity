"""Checks for Section 4 (lower bound): the trial exponent, the identities behind Lemma 4.18 and the window inequality.

Usage: python3 window.py
Parents: three with a continuous part, five with one gap (found by random search), three replica symmetric.
The window inequality is sampled at random points and by local maximisation, which is not a proof.
For the replica symmetric parents the hypotheses (H1) and (H4) of Theorem 4.1 are not checked here.
Floating point, not certified.
"""
import sys, warnings
import numpy as np
warnings.filterwarnings('ignore', category=RuntimeWarning)   # far-out trial points of the optimiser
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
class Mix:
    def __init__(s,c): s.c=dict(c)   # p->coef
    def f(s,t,d=0):
        t=np.asarray(t,float); r=0*t
        for p,c in s.c.items():
            k=1.
            for i in range(d): k*=(p-i)
            if k!=0: r=r+c*k*t**(p-d)
        return r
    def scale(s,q): return Mix({p:c/q**p for p,c in s.c.items()})
def norm(c):
    S=sum(p*v for p,v in c.items()); return Mix({p:v/S for p,v in c.items()})
class Parent:
    """x piecewise: on [0,qc] x(s)=xf(s) (may have atom at 0), 1 on [qs,1]"""
    def __init__(s,z,beta,q,qs,x,brk): s.z,s.b,s.q,s.qs,s.x,s.brk=z,beta,q,qs,x,brk; 
def branch_parent(xi,tc):
    phi=lambda t: xi.f(t,2)**-.5
    dphi=lambda t: -.5*xi.f(t,2)**-1.5*xi.f(t,3)
    Fc=phi(tc); d=1-tc; g=1-xi.f(tc,1); L=d/(g*Fc); b=(Fc-L)/d
    A=xi.f(1.)-xi.f(tc)-d*xi.f(tc,1)
    E=quad(lambda t: xi.f(t,2)**.5,0,tc)[0]+b*A+L*g
    S=.5*(np.log(Fc/L)-1+L/Fc-b*b*A)
    B=xi.f(1.,2); q=1/(1+L/b); z=xi.scale(q)
    x=lambda s: np.where(np.asarray(s)<q*tc,-dphi(np.asarray(s)/q)/b,1.)
    Pi=lambda s: np.where(np.asarray(s)<q*tc, q/b*phi(np.minimum(np.asarray(s),q*tc)/q), 1-np.asarray(s))
    P=Parent(z,b,q,q*tc,x,[]); P.Pi=Pi; P.E=float(E);P.S=float(S);P.L2B=float(L*L*B);P.u=float(b+dphi(tc)); P.L=float(L)
    P.gaps=[]
    return P
def is_I(xi):
    t=np.linspace(1e-3,1,4000); phi=xi.f(t,2)**-.5; dd=np.diff(phi,2); s=np.sign(dd); ch=np.where(np.diff(s)!=0)[0]
    return s[0],len(ch),(t[ch[0]] if len(ch) else None)
from scipy.optimize import fsolve
def solve_1rsb(z,b):
    # unknown m,qs: Psi(qs)=0, psi(qs)=0
    def eq(v):
        m,qs=v; P0=1-qs+m*qs
        r1=b*b*z.f(qs,1)-qs/(P0*(1-qs))
        r2=b*b*z.f(qs)-(1/m)*(np.log(P0/(1-qs))/m-qs/P0)
        return [float(r1),float(r2)]
    for m0 in (.2,.5,.8):
        for q0 in (.3,.5,.7,.85):
            try: v,i,ok,_=fsolve(eq,[m0,q0],full_output=1)
            except Exception: continue
            if ok==1 and max(map(abs,eq(v)))<1e-9 and 0.02<v[0]<.98 and .05<v[1]<.98: return v
def parent_1rsb(z,b):
    v=solve_1rsb(z,b)
    if v is None: return None
    m,qs=v; Pi=lambda s: np.where(np.asarray(s)<qs,1-qs+m*(qs-np.asarray(s)),1-np.asarray(s))
    def K(s):
        s=np.asarray(s,float); P0=1-qs+m*qs
        a=np.minimum(s,qs); k=(1/Pi(a)-1/P0)/m if m>0 else a
        k=np.where(s<=qs,(1/(1-qs+m*(qs-a))-1/P0)/m,(1/(1-qs)-1/P0)/m+1/(1-s)-1/(1-qs)); return k
    ss=np.linspace(0,.9995,20001); Psi=b*b*z.f(ss,1)-K(ss); psi=np.concatenate([[0],np.cumsum((Psi[1:]+Psi[:-1])/2*np.diff(ss))])
    if psi.max()>1e-6: return None
    idx=[i for i in range(len(ss)-1) if ss[i]>qs+.01 and Psi[i]>0>=Psi[i+1]]
    out=[]
    for i in idx:
        q=brentq(lambda s: float(b*b*z.f(s,1)-K(s)),ss[i],ss[i+1])
        L2B=b*b*(1-q)**2*z.f(q,2); H4=psi[i:].max()<=psi[i]+1e-7
        P=Parent(z,b,q,qs,lambda s: np.where(np.asarray(s)<qs,m,1.),[]); P.Pi=Pi; P.m=m; P.S=-psi[i]/2; P.L2B=float(L2B); P.H4=bool(H4 and psi[i]<0); out.append(P)
    return out
def find(n=4,seed=1):
    rng=np.random.default_rng(seed); res=[]
    for _ in range(4000):
        p1=rng.choice([3,4,5]); p2=rng.choice([20,31,40,61,80]); c={int(p1):1.,int(p2):float(10**rng.uniform(-2,0.5))}
        if rng.random()<.5: c[2]=float(rng.uniform(0,.3))
        z=Mix(c); b=float(rng.uniform(1.5,5))
        o=parent_1rsb(z,b)
        for P in o or []:
            if P.H4 and P.L2B<1: res.append(P)
        if len(res)>=n: break
    return res
def Kf(P):
    def K(s): return quad(lambda r: float(P.Pi(r))**-2,0,s,points=[P.qs] if 0<P.qs<s else None,epsabs=1e-12,limit=200)[0]
    return K
def grid(P,cells,kind):
    if P.qs==0: return np.array([0.])
    if kind=='1rsb': return np.array([0.,P.qs])
    return np.linspace(0,P.qs,cells+1)
class G:
    def __init__(s,P,qj):
        s.P=P;s.q=qj;s.k=len(qj)-1;s.Pi=P.Pi(qj)*1.; s.Pi[-1]=1-P.qs; z=P.z;b=P.b
        s.d=np.diff(qj);s.D=np.diff(z.f(qj,1));s.m=-np.diff(s.Pi)/s.d
        s.e=np.array([quad(lambda r:1/float(P.Pi(r)),0,x,epsabs=1e-12)[0]/b for x in qj])
        s.ss=np.append(s.d,1-P.qs)
    def cells(s):
        P=s.P;z=P.z;b=P.b;Pi=s.Pi;q=s.q; mu=b*Pi*z.f(q,2)+1/(b*Pi);U=.5*b*b*Pi**2*z.f(q,2)-np.log(b*Pi)
        F=b*s.e[-1]+.5*np.log(1-P.qs)+.5*b*b*(z.f(1.)-z.f(P.qs)-(1-P.qs)*z.f(P.qs,1))
        Pf=.5*(b*b*quad(lambda r:float(P.x(r)*z.f(r,1)),0,1,points=[P.qs] if P.qs else None)[0]+b*s.e[-1]+np.log(1-P.qs))
        Tr=[];Ex=[];DD=[]
        for j in range(1,s.k+1):
            d=s.d[j-1];D=s.D[j-1];m0=float(z.f(q[j])-z.f(q[j-1])-d*z.f(q[j-1],1))
            M=np.array([[m0,d*D],[d*D,d*D+d*d*float(z.f(q[j],2))]]);bj=np.array([s.e[j]-s.e[j-1],mu[j]*d]);l=np.array([b*s.m[j-1],b*Pi[j]/d])
            c=.5+.5*np.log(d/D)+U[j]
            Tr.append(c-l@bj+.5*l@M@l); 
            x=np.linalg.solve(M,bj); Ex.append(c-.5*bj@x); DD.append((x-l)@M@(x-l))
        return F-Pf,np.array(Tr),np.array(Ex),np.array(DD)
    def mtr(s,a,h):
        P=s.P;z=P.z;b=P.b;H=np.append(0,h) if s.k else np.array([0.]); H=H[:s.k+1]; dh=np.diff(H);z1=z.f(H,1)
        al=np.diff(z.f(H))-dh*z1[:-1]; alp=dh*np.diff(z1)
        return b*(z.f(a)-z.f(H[-1])-(a-H[-1])*z1[-1])+np.sum(b*s.m*al+b*s.Pi[1:]/s.d*alp)
    def tau_g(s,a,h):
        H=np.concatenate([[0],h,[a]]);dh=np.diff(H);return np.sum(dh**2/s.ss),np.sum(np.diff(s.P.z.f(H[:-1],1))**2/s.D)
    def etr(s,a,h):
        t,g=s.tau_g(a,h); A=s.P.q-t;B=s.P.z.f(s.P.q,1)-g
        return s.mtr(a,h)+np.sqrt(max(A,0)*max(B,0)),t
    def J(s,a,h):
        P=s.P;b=P.b;t,_=s.tau_g(a,h);H=np.append(0,h);z1=np.diff(P.z.f(H,1));ka=b*b*(1-a)
        return b*s.mtr(a,h)+(P.q-t)/(2*(1-a))+ka/2*(P.z.f(P.q,1)-b*b*np.sum(s.Pi[:-1]*s.Pi[1:]*z1**2/s.d))
    def Ehat(s,a):
        P=s.P;z=P.z;b=P.b;Q=P.qs
        return (b*s.e[-1]+b*b*(z.f(a)-z.f(Q)-(a-Q)*z.f(Q,1))+.5*b*b*(1-a)*(z.f(P.q,1)-z.f(Q,1))+(P.q-Q-(a-Q)**2/(1-Q))/(2*(1-a)))/b
    def E(s):
        P=s.P; return float(s.e[-1]-P.b*(1-P.qs)*P.z.f(P.qs,1)+P.b*(1-P.q)*P.z.f(P.q,1)+P.b*(P.z.f(P.q)-P.z.f(P.qs)))
    def Jid(s,a,h):  # rhs of (Tid) and (Jdiff)
        P=s.P;z=P.z;b=P.b;ka=b*b*(1-a);Pj=s.Pi[1:];n=np.diff(np.append(s.m,1))
        T=lambda x:x-ka*Pj*z.f(x,1); U=lambda x:z.f(x)-.5*ka*Pj*z.f(x,1)**2
        TT=np.concatenate([[0],T(h),[a]]); C=ka*z.f(a)+P.q/2+ka/2*(1-a)*z.f(P.q,1)
        r1=(C-.5*np.sum(np.diff(TT)**2/s.ss)-ka*np.sum(n*U(h)))/(1-a)
        qj=s.q[1:];D=T(h)-T(qj);DD=np.concatenate([[0],D,[0]]);I=U(h)-U(qj)-z.f(qj,1)*D
        em=s.Pi[:-1]*s.D/s.d-1/(b*b*Pj);ep=np.append(s.Pi[2:]*s.D[1:]/s.d[1:]-1/(b*b*Pj[:-1]),0)
        r2=(.5*np.sum(np.diff(DD)**2/s.ss)+ka*np.sum(n*I)-ka*np.sum(D*(em-ep)))/(1-a)
        Y2=np.sum(np.diff(DD)**2/s.ss)
        return r1,r2,ka*I*Pj/np.maximum(D**2,1e-300),D,Y2-np.sum(n*D**2/Pj),ka*Pj,np.sum(abs(em)+abs(ep))
def parents():
    out=[]
    for n,c,tc in [('FRSB 2+4',{2:.35,4:.075},.34),('FRSB 2+3+4+7',{2:.275,3:.1/3,4:.025,7:.25/7},.676),('FRSB 2+5',{2:.3,5:.08},.41)]:
        out.append((n,branch_parent(norm(c),tc),'frsb'))
    for i,P in enumerate(find(5)): out.append(('1RSB %s'%P.z.c,P,'1rsb'))
    # RS parents: 3+4+5+7
    for c in ({3:.2,4:.05},{2:.05,3:.2,7:.05},{3:1/3}):
        xi=norm(c);X=float(xi.f(1.));B=float(xi.f(1.,2))
        L=.93*B**-.5; b=1/L-L; S=.5*(-2*np.log(L)-1+L*L-b*b*X); q=1/(1+L/b)
        P=Parent(xi.scale(q),b,q,0.,lambda s:np.ones_like(np.asarray(s,float)),[]);P.Pi=lambda s:1-np.asarray(s,float);P.E=L+b*X;P.S=float(S);P.L2B=L*L*B; out.append(('RS %s'%c,P,'rs'))
    return out
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for n,P,kind in parents():
        print(n,'beta %.3f q %.4f q* %.4f S %.5f L2B %.3f'%(P.b,P.q,P.qs,P.S,P.L2B))
        for cells in ([5,10,20,40] if kind=='frsb' else [1]):
            g=G(P,grid(P,cells,kind)); dF,Tr,Ex,DD=(g.cells() if g.k else (0,np.zeros(1),np.zeros(1),np.zeros(1)))
            E=g.E(); 
            # window: random+local maximization of etr-Ehat with tau<=q
            dw=.4*(1-P.q)*min(.5,P.L2B**-.5-1); worst=-9;err1=err2=0;Imin=9;har=9;kth=0
            qj=g.q[1:]
            for it in range(3000):
                a=P.q+rng.uniform(-1,1)*2*dw*.99
                if g.k: 
                    h=rng.normal(size=g.k)*np.sqrt(P.q*qj)*rng.choice([.1,.5,1.]) if rng.random()<.5 else qj*(1+rng.normal(size=g.k)*rng.choice([.01,.1,1]))*rng.choice([-1,1],p=[.2,.8])
                    h=np.clip(h,-np.sqrt(P.q*qj),np.sqrt(P.q*qj))
                    r1,r2,Ir,D,H,kP,es=g.Jid(a,h); Jh=g.J(a,h)
                    err1=max(err1,abs(r1-Jh)); err2=max(err2,abs(g.J(a,qj)-Jh-r2)); Imin=min(Imin,Ir[abs(D)>1e-4].min(initial=9)); har=min(har,H)
                else: h=np.array([])
                v,t=g.etr(a,h)
                if t<=P.q: worst=max(worst,v-g.Ehat(a))
            if g.k:
                for it in range(12):
                    a=P.q+rng.uniform(-1,1)*2*dw; h0=qj*(1+.1*rng.normal(size=g.k)) if it%2 else -qj*rng.uniform(0,1.2)
                    obj=lambda h:-(g.etr(a,h)[0]-10*max(0,g.etr(a,h)[1]-P.q))
                    r=minimize(obj,h0,method='Powell',options=dict(maxiter=20000,xtol=1e-7,ftol=1e-12))
                    if g.etr(a,r.x)[1]<=P.q: worst=max(worst,-r.fun-g.Ehat(a))
            assert abs(dF)<1e-9 and abs(E-g.Ehat(P.q))<1e-9 and worst<1e-9 and err1<1e-9 and err2<1e-9 and Imin>-7/24 and har>-1e-9 and abs(Tr.sum()-Ex.sum()-DD.sum()/2)<1e-12 and Tr.sum()<2e-5
            print('  k=%d  F-P %.1e  sumTr %.2e  Lam %.2e  D/2 %.2e(chk %.1e) | E-Ehat(q) %.1e  max(etr-Ehat) %.2e  idT %.1e idJ %.1e  minI*Pi/D2 %.3f hardy>=%.1e'%(g.k,dF,Tr.sum(),Ex.sum(),DD.sum()/2,Tr.sum()-Ex.sum()-DD.sum()/2,E-g.Ehat(P.q),worst,err1,err2,Imin,har), '' if not hasattr(P,'E') else 'E err %.1e'%(E-P.E))

    print('OK')
