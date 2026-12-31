"""(X3) 의 구간 인증 (w=1, y 고정), 쌍대 상한. v'=xi''(p)=:V.
Theta_V(mu)<=t mu+g(t), g(t)=-1-log t-V t^2/2 (0<t<=1/sqrt V, mu>=2sqrt V). -d'S^{-1}d/2<=-v.d+v'Sv/2. c 에는 승수 lam>=0.
U_0(k): l,h 의 계수를 0 으로 만들면 상수 상한 Bd(k). k=p 에서 T 와 같고 1계 0 -> 2계<0. 나머지는 구간별 점검.
U_1,U_2: rho 부호의 승수 nu. 추가: s_tau, T<Sigma(E,y)."""
import sys,time;from cert_x2 import *;import numpy as np
from scipy.optimize import minimize
class Q(Pr):
    def SM(s,k):   # (H,dtau H,r d_e H; G,dtau G,r d_e G), 여기서 G=H. r^2=p-k^2
        o=s.s;p=s.p;r2=p-k*k;f0,f1,f2=(o.f(j,k) for j in range(3));v0,v1,v2=(o.f(j,p) for j in range(3))
        A_=[[f0,f1,0*k],[k*f1,k*f2+f1,0*k],[r2*f1,r2*f2,r2*f1]]
        S=[[None]*6 for _ in range(6)];U=[[o.X,A(1),A(0)],[A(1),o.B+1,A(0)],[A(0),A(0),r2]];W=[[v0,k*v1,r2*v1],[k*v1,v1+k*k*v2,k*r2*v2],[r2*v1,k*r2*v2,r2*v1+r2*r2*v2]]
        for i in range(3):
            for j in range(3):S[i][j]=U[i][j];S[3+i][3+j]=W[i][j];S[i][3+j]=A_[i][j];S[3+j][i]=A_[i][j]
        return S
    def d(s,k,h,l):sp=s.s.sp;return [s.E,s.y,A(0),h,l*k/sp,l*(s.p-k*k)/sp]
    def tV(s,mu):V=s.s.v;return (mu-(mu*mu-4*V).sqrt())/(2*V)
    def kkt(s,k,x):
        h,l,lam=x;o=s.s;v=solve(s.SM(k),[s.d(k,h,l)])[0];t=s.tV(l/o.sp);i0,i1,i2=o.cinv();sp=o.sp
        return [-v[3]-lam*(i0*h+i1*l),t/sp-v[4]*k/sp-v[5]*(s.p-k*k)/sp+lam*(t/sp-i1*h-i2*l),o.cval(h,l,t)],v,t
    def sol(s,k,x):
        x=[A(z.mid()) for z in x];e=A(10)**-25
        for it in range(40):
            F,v,t=s.kkt(k,x);J=[[None]*3 for _ in range(3)]
            for j in range(3):
                y=list(x);y[j]=y[j]+e;G=s.kkt(k,y)[0]
                for i in range(3):J[i][j]=(G[i]-F[i])/e
            JT=[[sum((J[q][i]*J[q][j] for q in range(3)),A(0)) for j in range(3)] for i in range(3)];b=[sum((J[q][i]*F[q] for q in range(3)),A(0)) for i in range(3)]
            st=solve(JT,[b])[0];x=[A((x[i]-st[i]).mid()) for i in range(3)]
            if all(abs(float(z.mid()))<1e-20 for z in st):break
        return x
    def bound(s,k,v,lam,t,ka=0):   # v 5개 자유 (v3 은 h 계수로 u 를 정함). k,v,lam,t 는 급수일 수도
        o=s.s;p=s.p;sp=o.sp;r2=p-k*k;S=s.SM(k);V=o.v;g=-1-t.log()-V*t*t/2;f1=o.f(1,k);Ap=o.Ap
        uh=-v[3]/lam;ul=((1+lam)*t/sp-v[4]*k/sp-v[5]*r2/sp-ka)/lam   # ka<=0: l>=l_edge 의 승수
        q=A(0)
        for i in range(6):
            for j in range(6):q=q+v[i]*v[j]*S[i][j]
        a,b,d=o.f(0,p),sp*Ap,Ap+p*V;qc=uh*uh*a+2*uh*ul*b+ul*ul*d
        return s.base(k,r2,f1)+lam*(half+(p/Ap).log()/2)+(1+lam)*g-v[0]*s.E-v[1]*s.y+q/2+lam*qc/2+ka*2*(p*V).sqrt()
    def base(s,k,r2,f1):return 1+s.s.B*s.ty*s.ty/2-s.ty.log()+(r2/(s.s.Ap-f1*f1)).log()/2
    def T0(s):return s.s.cval(s.h,s.l,s.t)+s.s.Gk(s.p,s.aj,s.E,s.y,s.ty)[0]
    def interior(s,k1,k2,e0,n=64):
        p=s.p;T=s.T0();x0=s.sol(p,[s.h,s.l,s.lam0()]);F,v0,t0=s.kkt(p,[s.h,s.l,x0[2]]);lam0=v0[3]/-(s.s.cinv()[0]*s.h+s.s.cinv()[1]*s.l)
        e=A(10)**-15;xp=s.sol(p+e,x0);xm=s.sol(p-e,x0);_,vp,tp=s.kkt(p+e,xp);_,vm,tm=s.kkt(p-e,xm);D=lambda a,b:A(((a-b)/(2*e)).mid())
        v1=[D(a,b) for a,b in zip(vp,vm)];l1=D(xp[2],xm[2]);t1=D(tp,tm);tc=lambda z:arb_series([z,1])
        def B(dl):return s.bound(arb_series([p+dl,1]),[arb_series([v0[i]+v1[i]*dl,v1[i]]) for i in range(6)],arb_series([lam0+l1*dl,l1]),arb_series([s.t+t1*dl,t1]))
        b=B(A(0));z0=b[0]-T;ok=bool(z0.contains(0) and b[1].contains(0) and z0.rad()<1e-25 and b[1].rad()<1e-25);wo=-9
        lim=1/s.s.v.sqrt();ok&=bool(lam0-abs(l1)*e0>0) and bool(s.t+abs(t1)*e0<lim)
        for i in range(-n,n):
            z=B(ball(A(i)*e0/n,A(i+1)*e0/n))[2]*2;ok&=bool(z<0);wo=max(wo,float((z.mid()+z.rad()).mid()) if z.is_finite() else 99)
        res=[(ok,'lam0 %.4f 0계 %s 1계 %s 2계<= %.2f'%(float(lam0.mid()),str(z0)[:18],str(b[1])[:18],wo))]
        for x,y in((k1,p-e0),(p+e0,k2)):
            st=[(x,y)];cnt=0;good=True
            while st:
                u,w=st.pop();cnt+=1;c=A(((u+w)/2).mid());hit=False
                try:
                    v,la,t,ka=s.dual(c)
                    if la>0 and t<=lim and t>0 and ka<=0:
                        b0=s.bound(arb_series([c,1]),v,la,t,ka);b2=s.bound(arb_series([ball(u,w),1]),v,la,t,ka)[2];dl=A(0,((w-u)/2).abs_upper());hit=bool(b0[0]+b0[1]*dl+b2*dl*dl<T)
                except (ZeroDivisionError,ValueError,AssertionError):pass
                if hit:continue
                if w-u<A(10)**-7 or cnt>4000:good=False;fail=float((c-p).mid());break
                st+=[(c,w),(u,c)] if x<p-e0 else [(u,c),(c,w)]
            res.append((good,cnt)+(() if good else ('실패 k-p=%.6f'%fail,)))
        return res
    def dual(s,c):   # 부동소수점으로 승수를 고른다 (엄밀성과 무관)
        from scipy.optimize import brentq,minimize_scalar
        f=lambda z:float(z.mid());p,sp,V=f(s.p),f(s.s.sp),f(s.s.v);k=f(c);Si=np.array([[f(z) for z in r] for r in s.inv(s.SM(c))]);i0,i1,i2=(f(z) for z in s.s.cinv())
        P=np.zeros((6,2));P[3,0]=1;P[4,1]=k/sp;P[5,1]=(p-k*k)/sp;d0=np.array([f(s.E),f(s.y),0,0,0,0]);Q=P.T@Si@P;L=P.T@Si@d0;C=np.array([[i0,i1],[i1,i2]]);le=2*sp*V**.5;c0=d0@Si@d0
        tt=lambda l:(l/sp-max((l/sp)**2-4*V,0)**.5)/2/V;th=lambda l:V*tt(l)**2/2-np.log(tt(l));cc=.5+.5*np.log(p/f(s.s.Ap))
        def inner(la):
            M=Q+la*C;hl=lambda l:-(L[0]+M[0,1]*l)/M[0,0];g=lambda l:(1+la)*tt(l)/sp-L[1]-M[0,1]*hl(l)-M[1,1]*l
            l=le if g(le)<=0 else brentq(g,le,50*le,xtol=1e-15);h=hl(l);z=np.array([h,l]);return z,min(g(l),0) if l==le else 0.,(1+la)*th(l)+la*cc-.5*z@M@z-L@z-.5*c0
        m=minimize_scalar(lambda x:inner(np.exp(x))[2],bounds=(-12,5),method='bounded',options=dict(xatol=1e-9));la=np.exp(m.x);z,ka,_=inner(la)
        v=Si@(d0+P@z);lim=A(float((1/s.s.v.sqrt()).lower())*(1-1e-13));t=A(float(tt(z[1])));return [A(float(q)) for q in v],A(float(la)),t if t<=lim else lim,A(float(ka))
    def inv(s,S):
        n=len(S);return solve(S,[[A(int(i==j)) for i in range(n)] for j in range(n)])
    def track(s,c,x0):
        n=1+int(abs(float((c-s.p).mid()))/.01);x=x0
        for j in range(1,n+1):x=s.sol(A((s.p+(c-s.p)*j/n).mid()),x)
        return x
    def lam0(s):i0,i1,_=s.s.cinv();v=solve(s.SM(s.p),[s.d(s.p,s.h,s.l)])[0];return -v[3]/(i0*s.h+i1*s.l)
    def edge(s,k,sg):   # sg=-1: rho<=0 (nu>=0), +1: rho>=0 (nu<=0)
        p=s.p;r2=p-k*k;sp=s.s.sp;S=s.SM(k);lim=1/s.s.v.sqrt();cst=s.base(k,r2,s.s.f(1,k))
        def val(x,ex):
            nu,t=x[3],x[4];v=[x[0],x[1],x[2],0,-nu*ex['r2']/ex['sp'],(t+nu*k_(ex))/ex['r2'] if False else t/ex['r2']+nu*ex['k']/ex['sp']]
            q=0
            for i in range(6):
                for j in range(6):q=q+v[i]*v[j]*ex['S'][i][j]
            return ex['c']-1-ex['log'](t)-ex['V']*t*t/2-v[0]*ex['E']-v[1]*ex['y']+q/2
        f=lambda z:float(z.mid());ef=dict(k=f(k),r2=f(r2),sp=f(sp),S=[[f(z) for z in r] for r in S],c=f(cst),V=f(s.s.v),E=f(s.E),y=f(s.y),log=np.log)
        best=None
        for n0 in(.5,5.):
            for tt in(.5,.95):
                m=minimize(lambda x:val(x,ef),[1.,.3,0.,-sg*n0,tt*f(lim)],method='L-BFGS-B',bounds=[(None,None)]*3+[(0,None) if sg<0 else (None,0),(1e-3,f(lim)*(1-1e-9))],options=dict(maxiter=3000,ftol=1e-15,gtol=1e-10))
                if best is None or m.fun<best.fun:best=m
        x=[A(float(z)) for z in best.x];assert (x[3]>=0 if sg<0 else x[3]<=0) and x[4]<=lim and x[4]>0
        return val(x,dict(k=k,r2=r2,sp=sp,S=S,c=cst,V=s.s.v,E=s.E,y=s.y,log=lambda t:t.log()))
    def extra(s):
        o=s.s;p=s.p;f=o.f;X,B=o.X,o.B;det=X*(B+1)-1;Sg=half+B*s.ty*s.ty/2-s.ty.log()-((B+1)*s.E**2-2*s.E*s.y+X*s.y**2)/det/2
        r2=p-p*p;A1,A2,A3=f(1,p),f(2,p),f(3,p);v=solve(s.SM(p),[s.d(p,s.h,s.l)])[0]   # e 성분은 r 배
        a0=v[3]*A2*r2+v[4]*A3*r2+v[5]*2*A2*r2   # d_e^2 H(tau) 와 G(z) 자료의 공분산
        return Sg,a0-s.y+s.ty*(B-A2*A2*r2/(A1-A1*A1))
if __name__=='__main__':
    n=sys.argv[1];t0=time.time();P=Q(n);T=P.T0();fl=lambda z:float(z.mid());Sg,st=P.extra();d=lambda x:A(int(round(x*10**6)))/10**6
    print(n,'T %.11f Sigma(E,y) %.9f T<Sigma %s s_tau %.4f (!=0: %s)'%(fl(T),fl(Sg),bool(T<Sg),fl(st),bool(st<0)),flush=True)
    if len(sys.argv)<3:
        for sg,L in((-1,(-.03,-.06,-.08,-.1,-.12)),(1,(.003,.006,.009,.011,.013,.015))):print('  경계',sg,' '.join('%+.3f:%+.4f'%(x,fl(P.edge(P.p+d(x),sg)-T)) for x in L),flush=True)
    else:
        k1,k2=P.p+d(float(sys.argv[2])),P.p+d(float(sys.argv[3]));e1,e2=P.edge(k1,-1),P.edge(k2,1);print('  U1<=T',bool(e1<=T),'%+.5f'%fl(e1-T),'U2<=T',bool(e2<=T),'%+.5f'%fl(e2-T),'%.0fs'%(time.time()-t0),flush=True)
        for e in(.0002,.00005,.00001):
            r=P.interior(k1,k2,d(e));print('  U0 가운데 폭',e,r,'%.0fs'%(time.time()-t0),flush=True)
            if all(z[0] for z in r):print('  => (X3) 인증',flush=True);break
