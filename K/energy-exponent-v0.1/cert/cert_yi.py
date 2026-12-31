"""정리 Y 의 구간 인증, p 가 공 P=[p0-r,p0+r] 전체일 때.
해: c(t,p)=0 을 구간 뉴턴으로 t(P) 에 가두고, p 의 미분은 음함수로 (모든 p in P 에서 참). 나머지 자료는 p 의 닫힌 식.
값: x(P) = x(p0)+x'(p0)d+x''(P)d^2/2. 떨어진 구역: p0 에서의 상한 + r*sup_P|d/dp| (승수는 숫자로 고정)."""
import sys,time;from cert_y import *
if not __debug__:raise SystemExit('assert 가 꺼진 채로는 인증이 아니다 (python -O 금지)')
def ser(P,n=3):return arb_series([P,1],prec=n) if False else arb_series([P,1])
def sc(x,j):return x[j] if isinstance(x,arb_series) else (A(x) if j==0 else A(0))
def cfun(C,p,t):   # 단항식 둘: 이차형식 = sum a_k^2/(c_k p^k), h=sum a_k, l sqrt p=sum k a_k. 뺄셈 상쇄가 없다
    o=Cx(C,p);k1,k2=sorted(o.c);w1,w2=o.c[k1]*p**k1,o.c[k2]*p**k2;L=p*(1/t+o.v*t);n=k2-k1
    # c_l=0: t=p(a2/w2-a1/w1)/n (sqrt p l 의 미분), k1 a1+k2 a2=L
    a1=(L/k2-n*t*w2/p)/(A(k1)/k2+w2/w1);a2=(L-k1*a1)/k2;h=a1+a2;l=L/o.sp
    return half+o.v*t*t/2-t.log()+(p/o.Ap).log()/2-(a1*a1/w1+a2*a2/w2)/2,h,l,o,{k1:a1,k2:a2},a1*a1/w1+a2*a2/w2
def tnewton(C,p0,r,t0):   # t0: p0 에서의 근 (공). 반환 T: 모든 p in P 에 근이 T 안에 정확히 하나
    P=A(p0,r);tm=A(t0.mid());c0=cfun(C,p0,tm)[0];cp=lambda T:cfun(C,ser(P),T)[0][1]
    c1=c0+cp(tm)*A(0,r);ct=cfun(C,p0,ser(tm))[0][1];w=abs(c1/ct).upper()*2+A(10)**-40
    for _ in range(12):
        T=A(tm,w);d=cfun(C,P,ser(T))[0][1]
        if not d.contains(0):
            N=tm-c1/d
            if T.contains_interior(N) if hasattr(T,'contains_interior') else (N.lower()>T.lower() and N.upper()<T.upper()):return A(N.mid(),N.rad())
        w=w*2
    raise ValueError('t 구간 뉴턴 실패')
def tser(C,ps,T,n=3):   # t(p) 의 급수
    co=[T];q=cfun(C,ps[0],ser(T))[0][1]
    for j in range(1,n):co.append(-cfun(C,ps,arb_series(co+[0]))[0][j]/q)
    return arb_series(co)
class YS(Y):
    def __init__(s,C,p,t):   # p, t 급수 (또는 공). Y.__init__ 의 식을 그대로, 부호 검사는 밖에서
        c,h,l,o,s.aj,s.q1=cfun(C,p,t);s.C=C;s.s=o;s.p=p;s.deg=max(C);s.t,s.h,s.l=t,h,l;s.fin()
    def fin(s):
        o=s.s;p=s.p;v,a,B=o.v,o.Ap,o.B;la=s.l/o.sp
        g=1/s.t/1 ;g=(la+(la*la-4*v).sqrt())/2 if s.t is None else 1/s.t   # la=1/t+vt, t<1/sqrt v 이면 g=1/t
        u=g/(1-a);m=(1-p)*u;s.ty=m;s.y=1/m+B*m;s.beta=1/(m*(1-a))-u;Dp=m+s.beta*(1-p);s.E=s.h+s.beta*(o.X-o.f(0,p))+m-a*Dp
        s.m,s.m1=o.mean(s.aj,p);s.r2=1-p;s.P0=o.ph(p,s.r2);s.T=((Dp/m).log()-s.beta*(s.E-s.h))/2;s.Q1=1+(s.r2/s.P0['w']).log()+B*m*m-2*m.log()-2*s.T
def taylor(a,b,r,m=3):   # a: p0 의 급수, b: P 의 급수 (길이 n+1). P 위의 m 계까지 계수
    n=ctx.cap-1;dl=A(0,r);pw=[A(1)];out=[]
    for _ in range(n):pw.append(pw[-1]*dl)
    for j in range(m):   # x_j(p0+d)=sum_{i<n-j} C(i+j,j) a_{i+j} d^i + C(n,j) b_n d^{n-j}
        from math import comb
        out.append(sum((comb(i+j,j)*a[i+j]*pw[i] for i in range(n-j)),A(0))+comb(n,j)*b[n]*pw[n-j])
    return out
def lift(x):return x if isinstance(x,arb_series) else arb_series([x])
def amax(a,b):
    if not(a.is_finite() and b.is_finite()):raise ValueError('유한하지 않음')
    a,b=a.upper(),b.upper();return a if a>=b else b
def up0(x):return A(max(float(x.upper()),0.)*(1+1e-14)) if x.is_finite() else x   # x*s^2, s in [-1,1]
FLD=('t','h','l','ty','y','beta','E','m','m1','q1','T','Q1')
def scale(x,d):   # x(p0+s d) 의 s 급수
    out=[];w=A(1)
    for j in range(ctx.cap):out.append(sc(x,j)*w);w=w*d
    return arb_series(out)
class Box:
    """한 공 P. X: p0 에서의 급수 자료, B: P 위의 급수 자료 (조인 계수). 방향 급수: p=p0+s d, 다른 변수=c+s e, s in [0,1]."""
    def __init__(s,C,p0,r,n=8,m=3):
        s.C=C;s.p0=p0;s.r=r;s.P=A(p0,r);s.n=n;s.m=m;ctx.cap=3;s.b=Y(C,p0);s.b.C=C;s.b.prep()
        T=tnewton(C,p0,r,s.b.t);s.tball=T;ctx.cap=n
        s.X=YS(C,ser(p0),tser(C,ser(p0),s.b.t,n));s.B=YS(C,ser(s.P),tser(C,ser(s.P),T,n));s.tight(s.X,s.B);s.dl=A(0,r)
        ctx.cap=3;s.x1,s.x0=(s.dirobj(s.X,p0,q) for q in(r,A(0)));s.y1,s.y0=(s.dirobj(s.B,s.P,q) for q in(r,A(0)));s.o=s.ballobj()
    def tight(s,X,B):
        for z in FLD:setattr(B,z,arb_series(taylor(getattr(X,z),getattr(B,z),s.r,s.n)))
        for k in B.aj:B.aj[k]=arb_series(taylor(X.aj[k],B.aj[k],s.r,s.n))
    def mk(s,S,p,f):
        o=YS.__new__(YS);o.C=s.C;o.p=p;o.s=Cx(s.C,p);o.deg=max(s.C)
        for z in FLD:setattr(o,z,f(getattr(S,z)))
        o.aj={k:f(v) for k,v in S.aj.items()};o.r2=1-p;o.P0=o.s.ph(p,o.r2);return o
    def dirobj(s,S,p,q):return s.mk(S,arb_series([p,q]),lambda x:scale(x,q))
    def ballobj(s):return s.mk(s.B,s.P,lambda x:x[0])
    def dirval(s,fn,c,e):   # P x [c-e,c+e] 위의 상한. 기울기는 정확한 수 (r,e) 로 두고 (상관 유지) 부호는 끝에서 절댓값으로
        e=A((e+PAD).upper());K=A(c,e);Z=lambda b,x:arb_series([b,x]);z0=A(0)
        f=fn(s.x1,Z(c,z0));g=fn(s.x0,Z(c,e));a,b,h=(sc(fn(o,Z(K,q)),2) for o,q in((s.y1,z0),(s.y0,e),(s.y1,e)))
        return sc(f,0)+abs(sc(f,1))+abs(sc(g,1))+up0(a)+up0(b)+abs(h-a-b)
    def vsolve(s,mk):   # mk(자료)-> S,d. 모든 p in P 의 S^{-1}d 를 가둠
        ctx.cap=s.n;S,d=mk(s.X);N=len(d);v=solve(S,[d])[0];co=[[A(z[j].mid()) for j in range(s.n-1)] for z in v]
        def res(S,d,z):
            V=[arb_series(c+[0])(z) if False else sum((c[j]*z**j for j in range(1,s.n-1)),arb_series([c[0]])) for c in co];return [d[i]-dot(S[i],V) for i in range(N)]
        S1,d1=mk(s.B);r0=res(S,d,arb_series([0,1]));r1=res(S1,d1,arb_series([s.dl,1]));r=[taylor(a,b,s.r,1)[0] for a,b in zip(r0,r1)]
        Sm=[[A(sc(z,0).mid()) for z in q] for q in S];I=solve(Sm,[[A(int(i==j)) for i in range(N)] for j in range(N)]);R=[[A(I[j][i].mid()) for j in range(N)] for i in range(N)]
        St=[[taylor(lift(S[i][j]),lift(S1[i][j]),s.r,1)[0] for j in range(N)] for i in range(N)]   # 원소마다 조인다
        M=[[abs((1 if i==j else 0)-sum((R[i][k]*St[k][j] for k in range(N)),A(0))).upper() for j in range(N)] for i in range(N)]
        W=np.ones(N);F=np.array([[float(z) for z in q] for q in M])+1e-30
        for _ in range(60):W=F@W;W/=W.max();W=np.maximum(W,1e-12)
        W=[A(float(z)) for z in W];q=A(0);er=A(0)   # |e|<=|R r|+M|e| -> |e_i|<=W_i max(|Rr|/W)/(1-q)
        for i in range(N):q=amax(q,sum((M[i][j]*W[j] for j in range(N)),A(0))/W[i]);er=amax(er,abs(dot(R[i],r))/W[i])
        assert q<1,('전처리 실패',str(q)[:20]);e=[(er/(1-q)*w).upper() for w in W];s.lastq=float(q.mid()),float(max(e))
        pw=[A(1)]
        for j in range(s.n):pw.append(pw[-1]*s.dl)
        ctx.cap=s.m;return [sum((c[j]*pw[j] for j in range(s.n-1)),A(0))+A(0,x) for c,x in zip(co,e)]
    def su0(s,o):   # k=p 에서 U_0 의 핵과 자료
        p=o.p;k=p;sp=o.s.sp;S=o.SM(k);return S,[o.E,o.y,A(0),o.h,o.l*k/sp,o.l*(p-k*k)/sp]
    def sL(s,k):
        def f(o):a=(o.R(k)/2).sqrt();S,d,_=o.mat(k,a);return o.full(S),d
        return f

    def dv(s,x):return A(sc(x,0).mid())
    def poly2(s,a,b):return arb_series([a,b])
    # --- L1, L2.  a=sqrt(R) z, z in [0,1]
    def Lval(s,k,v,u,w):   # [u,w] 에서의 상한
        Lw=(2*w*w).log()/2 if u<w/2 else None
        def fn(o,z):
            R=o.R(k);a=R.sqrt()*z;S,d,g=o.mat(k,a);n=len(d);q=A(0)
            for i in range(n):
                q=q+2*v[i]*d[i]-v[i]*v[i]*S[i][i]
                for j in range(i+1,n):q=q-2*v[i]*v[j]*S[i][j]
            return (Lw if Lw is not None else (2*z*z).log()/2)+(R*g).log()/2-q+(o.q1 if k==1 else o.Q1)
        return s.dirval(fn,A(((u+w)/2).mid()),(w-u)/2)
    def farL(s,k,x,y,nmax=20000,wmin=1e-7):
        R=s.b.R(k).sqrt();st=[(x,y)];n=0;ctx.cap=s.m
        while st:
            u,w=st.pop();n+=1;c=A(((u+w)/2).mid());hit=False
            for ref in [c]+([A(1)/1000,A(1)/200,A(1)/50] if c<.02 else []):
                try:
                    S,d,_=s.b.mat(k,R*ref);v=[A(z.mid()) for z in solve(s.b.full(S),[d])[0]]
                    if ref is not c:f=A((50/dot(d,v)).mid());v=[A((f*z).mid()) for z in v]
                    hit=bool(s.Lval(k,v,u,w)<0)
                except (ZeroDivisionError,ValueError):pass
                if hit:break
            if hit:continue
            if w-u<wmin or n>nmax:return False,n,float(c.mid())
            st+=[(u,c),(c,w)]
        return True,n
    def nearL(s,k,e0,n=24):
        v0=s.vsolve(s.sL(k));ctx.cap=3;b=s.b;R=b.R(k).sqrt();z0=1/A(2).sqrt()
        S,d,_=b.mat(k,R*arb_series([z0,1]));v1=[A(sc(z,1).mid()) for z in solve(b.full(S),[d])[0]];o=s.o;Rb=o.R(k).sqrt();wo=-1e9
        for i in range(-n,n):
            x=ball(A(i)*e0/n,A(i+1)*e0/n);z=arb_series([z0+x,1]);S,d,g=o.mat(k,Rb*z);N=len(d);v=[arb_series([v0[j]+v1[j]*x,v1[j]]) for j in range(N)];q=arb_series([0])
            for p_ in range(N):
                q=q+2*v[p_]*d[p_]-v[p_]*v[p_]*S[p_][p_]
                for j in range(p_+1,N):q=q-2*v[p_]*v[j]*S[p_][j]
            f=((z*z*g).log()/2-q)[2]*2;wo=max(wo,float(f.upper()) if f.is_finite() else 1e9)
        return wo<0,wo
    def L(s,k,e0):
        e0=num(e0);z0=1/A(2).sqrt();r=[s.nearL(k,e0)]
        ev=k==1 and all(j%2==0 for j in s.C)
        if not ev:r.append(s.farL(k,A(0),A((z0-e0).upper())))
        r.append(s.farL(k,A((z0+e0).lower()),A(1)));return r
    # --- U_0. k=p+kap
    def nearU(s,e0,n=24):
        v0=s.vsolve(s.su0);ctx.cap=3;b=s.b;pm=b.p;x0=[b.h,b.l,b.lam0(),b.y];e=A(10)**-15
        xx=[b.sol4(pm+e,x0),b.sol4(pm-e,x0)];(_,vp,tp,yp),(_,vm,tm,ym)=[b.kkt4(pm+q,x) for q,x in zip((e,-e),xx)];D=lambda a,b:A(((a-b)/(2*e)).mid())
        v1=[D(a,b) for a,b in zip(vp,vm)];l1=D(xx[0][2],xx[1][2]);t1=D(tp,tm);w1=D(yp,ym);o=s.o;
        lam0=-v0[3]/s.uh();wo=-1e9
        ok=bool(lam0-abs(l1)*e0>0) and bool(o.t+abs(t1)*e0<1/o.s.v.sqrt()) and bool(o.ty+abs(w1)*e0<1/o.s.B.sqrt())
        for i in range(-n,n):
            x=ball(A(i)*e0/n,A(i+1)*e0/n);S=lambda a,b:arb_series([a+b*x,b])
            f=o.bd(arb_series([o.p+x,1]),[S(v0[j],v1[j]) for j in range(6)],S(lam0,l1),S(o.t,t1),S(o.ty,w1))[2]*2;wo=max(wo,float(f.upper()) if f.is_finite() else 1e9)
        return ok and wo<0,wo
    def uh(s):   # i0 h+i1 l 을 조여서
        f=lambda o:(lambda i:i[0]*o.h+i[1]*o.l)(o.s.cinv());c=ctx.cap;ctx.cap=s.n;r=taylor(f(s.X),f(s.B),s.r,1)[0];ctx.cap=c;return r
    def farU(s,x,y,left,wmin=1e-7,nmax=4000):   # x,y: kap
        ctx.cap=s.m;b=s.b;o=s.o;lt=A((1/o.s.v.sqrt()).lower())*(1-A(10)**-13);st=[(x,y)];n=0;last=None
        while st:
            u,w=st.pop();n+=1;c=A(((u+w)/2).mid());hit=False
            for how in(0,1):   # 1: 최적화가 엉뚱한 승수를 주면 바로 앞 구간에서 통과한 승수 (허용되는 승수면 무엇이든 엄밀하다)
                try:
                    if how and last is None:break
                    v,la,t,ty,ka=last if how else b.dual(A((b.p+c).mid()));t=t if t<lt else A(lt.mid())*(1-A(10)**-13);assert t<=lt and t>0 and la>0 and ka<=0 and ty>0 and ty*ty*o.s.B<=1
                    hit=bool(s.dirval(lambda q,z:q.bd(q.p+z,v,la,t,ty,ka)-q.T,c,(w-u)/2)<0)
                except (ZeroDivisionError,ValueError,AssertionError,np.linalg.LinAlgError):pass
                if hit:last=(v,la,t,ty,ka);break
            if hit:continue
            if w-u<wmin or n>nmax:return False,n,float(c.mid())
            st+=[(c,w),(u,c)] if left else [(u,c),(c,w)]
        return True,n

    def edgeU(s,kap,sg):   # U_1 (sg=-1), U_2 (+1) 에서 T 를 뺀 상한. h<=h*(p) (S_p 의 바닥값) 을 승수 -v3>=0 으로 쓴다
        b=s.b;f=lambda z:float(z.mid());p=b.p;k=p+kap;r2=p-k*k;S=np.array([[f(z) for z in r] for r in b.St(k)]);B=f(b.s.B);V=f(b.s.v);sp=f(b.s.sp);kf,rf,E,pr,hs=f(k),f(r2),f(b.E),f(b.pre(k)),f(b.h);lt,lB=float((1/s.o.s.v.sqrt()).lower())*(1-1e-12),B**-.5   # lt: 공 전체에서 허용되는 t
        def ff(x):   # x=(v0, ty, v2, nu, t, v3, eta). eta>=0 은 mu>=2 sqrt V 의 승수. 값과 기울기
            t=x[1];y=1/t+B*t;ka=t/2-1/(2*B*t);v=np.array([x[0],ka,x[2],x[5],-x[3]*rf/sp,(x[4]+x[6])/rf+x[3]*kf/sp]);Sv=S@v
            F=1+B*t*t/2-np.log(t)-y*y/4/B-ka*y+pr-1-np.log(x[4])-V*x[4]**2/2-x[0]*E-x[5]*hs-2*V**.5*x[6]+v@Sv/2
            dk=.5+1/(2*B*t*t);return F,np.array([Sv[0]-E,dk*(Sv[1]-y),Sv[2],-Sv[4]*rf/sp+Sv[5]*kf/sp,-1/x[4]-V*x[4]+Sv[5]/rf,Sv[3]-hs,Sv[5]/rf-2*V**.5])
        best=None
        for n0,v3 in((.5,-.5),(5.,-.5),(.5,-3.),(3.,-3.)):
            for tt in(.5,.95):
                m=minimize(ff,[4.,.9*lB,0.,-sg*n0,tt*lt,v3,.01],jac=True,method='L-BFGS-B',bounds=[(None,None),(1e-4,lB*(1-1e-9)),(None,None),(0,None) if sg<0 else (None,0),(1e-4,lt),(None,0),(0,None)],options=dict(maxiter=5000,maxcor=30,ftol=1e-15,gtol=1e-10))
                if best is None or m.fun<best.fun:best=m
        x=[A(float(z)) for z in best.x];assert (x[3]>=0 if sg<0 else x[3]<=0) and x[4]>0 and x[4]<=1/s.o.s.v.sqrt() and x[1]>0 and x[1]<=1/b.s.B.sqrt() and x[5]<=0 and x[6]>=0
        def fn(o,z):
            k=o.p+z;r2=o.p-k*k;S=o.St(k);sp=o.s.sp;ka,cs=o.cy(x[1]);t=x[4];v=[x[0],ka,x[2],x[5],-x[3]*r2/sp,(t+x[6])/r2+x[3]*k/sp];q=A(0)
            for i in range(6):
                for j in range(6):q=q+v[i]*v[j]*S[i][j]
            return cs+o.pre(k)-1-t.log()-o.s.v*t*t/2-x[0]*o.E-x[5]*o.h-x[6]*2*o.s.v.sqrt()+q/2-o.T
        ctx.cap=3;return s.dirval(fn,kap,A(0))
    def scal(s):
        ctx.cap=s.n
        def tg(f):return taylor(lift(f(s.X)),lift(f(s.B)),s.r,1)[0]
        def Sg(o):
            X,B=o.s.X,o.s.B;det=X*(B+1)-1;return half+B*o.ty*o.ty/2-o.ty.log()-((B+1)*o.E**2-2*o.E*o.y+X*o.y**2)/det/2-o.T
        gap=tg(Sg);v=s.vsolve(s.su0);ctx.cap=s.n;p=s.P
        c=[tg(lambda o:o.s.f(2,o.p)*(o.p-o.p*o.p)),tg(lambda o:o.s.f(3,o.p)*(o.p-o.p*o.p)),tg(lambda o:-o.y+o.ty*(o.s.B-o.s.f(2,o.p)**2*(o.p-o.p*o.p)/(o.s.f(1,o.p)-o.s.f(1,o.p)**2)))]
        st=v[3]*c[0]+v[4]*c[1]+v[5]*2*c[0]+c[2];o=s.o;T,E=s.B.T,s.B.E
        def cb(o):q=o.s;a=q.f(0,o.p);w=o.p.sqrt()*q.f(1,o.p);d=q.f(1,o.p)+o.p*q.f(2,o.p);return (d*o.h-w*o.l)/(a*d-w*w)   # b0=-c_h
        b0,be=tg(cb),tg(lambda o:o.beta)
        ok=dict(b0=bool(b0>0) and bool(be>b0),TltSigma=bool(gap>0),s_tau=bool(st<0),y_edge=bool(o.ty>0) and bool(o.ty<1/o.s.B.sqrt()),t_edge=bool(o.t>0) and bool(o.t<1/o.s.v.sqrt()),dE=bool(E[1]>0),dT=bool(T[1]<0))
        return ok,st,gap
def ident(b):   # p0 에서 0계=T(또는 0), 1계=0 을 실제로 확인. T 를 옮긴 거짓 주장을 여기서 잡는다
    ctx.cap=3;y=b.b;p=y.p;x0=[y.h,y.l,y.lam0(),y.y];_,v,t,ty=y.kkt4(p,x0);S=lambda a:arb_series([a,1])
    f=y.bd(arb_series([p,1]),[S(z) for z in v],S(x0[2]),S(y.t),S(y.ty));g=f[0]-y.T;ok=g.contains(0) and f[1].contains(0) and g.rad()<1e-30 and f[1].rad()<1e-28
    for k in(1,2):
        R=(y.R(k)/2).sqrt();S_,d,G=y.mat(k,R*arb_series([1,1]));S_=y.full(S_);n=len(d);u=[z[0] for z in solve(S_,[d])[0]]
        z=arb_series([1,1]);q=2*dot(u,d)-sum((u[i]*u[j]*S_[i][j] for i in range(n) for j in range(n)),arb_series([0]));F=(2*R*R*z*z*G).log()/2-q+(y.q1 if k==1 else y.Q1)
        ok=ok and F[0].contains(0) and F[1].contains(0) and F[0].rad()<1e-30 and F[1].rad()<1e-28
    return bool(ok)
def check(C,p0,r,K1=(-.08,-.05,-.04,-.03,-.02,-.013,-.008,-.1),K2=(.022,.018,.014,.01,.007,.004,.0025,.024),dT=None):   # 한 공. 반환 (통과, 기록)
    t0=time.time();b=Box(C,p0,r);rec={}
    if dT is not None:   # 음성 대조: T 를 dT 만큼 옮긴다
        for o in(b.b,b.X,b.B,b.x1,b.x0,b.y1,b.y0,b.o):o.T=o.T+dT
    x,st,gap=b.scal();rec['X0']=[k for k,v in x.items() if not v] or 'ok'
    rec['id']='ok' if ident(b) else 'fail'
    for k in(1,2):
        for e in('0.02','0.01','0.005'):
            l=b.L(k,e)
            if all(q[0] for q in l):break
        rec['L%d'%k]='ok %s n=%d'%(e,sum(q[1] for q in l[1:])) if all(q[0] for q in l) else str(l)
    def pick(K,sg):
        z=None
        for k in K:
            k=A(int(round(k*10**4)))/10**4;z=b.edgeU(k,sg)
            if z<0:return k,z
        return None,z
    k1,z1=pick(K1,-1);k2,z2=pick(K2,1);rec['U12']='ok %.4f %.4f'%(float(k1.mid()),float(k2.mid())) if k1 is not None and k2 is not None else 'fail %s %s'%(z1.str(5),z2.str(5))
    if k1 is not None and k2 is not None:
        for e in('0.0008','0.0005','0.0003','0.0002','0.0001','0.00005'):
            q=num(e);n=b.nearU(q)
            if n[0]:break
        if n[0]:
            u=b.farU(k1,-q,True);w=b.farU(q,k2,False);rec['U0']='ok %s n=%d'%(e,u[1]+w[1]) if u[0] and w[0] else 'fail far %s %s %s'%(e,u,w)
        else:rec['U0']='fail near %s'%(n,)
    else:rec['U0']='skip'
    TT=b.B.T[0];rec['Tsign']=1 if TT>0 else(-1 if TT<0 else 0);rec['T']=TT.str(6);rec['E']=(b.B.E[0]/b.b.s.Eb).str(9);rec['s']='%.1f'%(time.time()-t0)
    return all(str(rec[k]).startswith('ok') for k in('X0','id','L1','L2','U12','U0')),rec
if __name__=="__main__":
    print(sys.argv[1:],*check(MIX['4+40_.15'],num(sys.argv[1]),num(sys.argv[2]),dT=num(sys.argv[3]) if len(sys.argv)>3 else None),flush=True)
