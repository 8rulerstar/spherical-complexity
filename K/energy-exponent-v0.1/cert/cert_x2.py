"""(X1),(X2) 의 구간 인증, 역행렬 없이. S(a)>=0 이므로 d'S^{-1}d >= 2v.d - v'Sv (모든 v).
변수 a: w=2a^2-r^2 (L1 은 t=2a^2-p), 0<=a<=r. S(a), d(a) 는 a 의 다항식 -> 중심에서 정확히 전개한 뒤 구간을 넣는다.
가운데 (w=0): v=v0+v1(a-a0), v0=S^{-1}d. F(a0)=0, F'(a0)=0 (식으로) 이고 F''<0 이면 F<=0."""
import sys,time;from cert_x import *
J={'3+16':({3:A(1),16:A(1)/16},'0.884573',1.0017),'3+30a':({3:A(1),30:A(1)/50},'0.917239',1.00612),'3+30b':({3:A(1),30:A(1)/50},'0.92873',1.00211)}
class Pr:
    def __init__(s,name):
        C,ps,ye=J[name];a,b=ps.split('.');p=A(int(b))/A(10)**len(b);s.s=o=Cx(C,p);s.p=p;s.deg=max(C)
        s.t,s.h,s.l=o.ground();s.aj=o.split(s.h,s.l);s.y,s.E,s.ty=o.Ey(s.aj,2*o.B.sqrt()*A(ye),A(2)/10**4)
        s.m,s.m1=o.mean(s.aj,p);i0,i1,i2=o.cinv();h,l=s.h,s.l;s.q1=i0*h*h+2*i1*h*l+i2*l*l
        _,r,_,S=o.S1(p);d=[s.E-s.m,s.y*o.sp-s.m1,s.y*r];s.u=solve(S,[d])[0];s.Q1=dot(d,s.u);s.r2=1-p;s.P0=o.ph(p,s.r2)
    def mat(s,k,a):   # k=1,2 ; a 는 arb 또는 급수 -> S,d,rat 의 로그 인자 (rat = 2a^2/r^2 * g)
        o=s.s;p=s.p
        if k==1:
            t=2*a*a-p;f=[o.f(j,p) for j in range(3)];g=[o.f(j,t) for j in range(3)];q=o.dd(1,p,t);D=2*q;ls=s.l/o.sp
            S=[[f[0]+g[0],a*(f[1]+g[1]),f[1]-g[1]],[0,f[1]+g[1]+a*a*(f[2]+g[2]),a*(f[2]-g[2])],[0,0,D+f[2]+g[2]]];d=[s.h+0*a,ls*a,ls+0*a]
            return S,d,(1/(p*p))/(q/f[1]*(1+g[1]/f[1]))
        w=2*a*a-s.r2;P0=s.P0;sp=o.sp;e,e1=o.e(p),o.e(p,1);q=p+w;f0,f1,f2=(o.f(j,q) for j in range(3))
        P=dict(o=f0-o.f(0,p)-e*e*w,a=f1-o.f(1,p)-e*e1*w,aa=(f1-o.f(1,p))/p+(f2-o.f(2,p))-e1*e1*w,w=f1-e*e,aw=f2-e*e1,ww=f2);D=2*o.dd(1,A(1),q)
        S=[[P0['o']+P['o'],sp*(P0['a']+P['a']),a*(P0['w']+P['w']),P0['w']-P['w']],[0,p*(P0['aa']+P['aa']),sp*a*(P0['aw']+P['aw']),sp*(P0['aw']-P['aw'])],
           [0,0,P0['w']+P['w']+a*a*(P0['ww']+P['ww']),a*(P0['ww']-P['ww'])],[0,0,0,D+P0['ww']+P['ww']]]
        return S,[s.E-s.m+0*a,s.y*sp-s.m1+0*a,s.y*a,s.y+0*a],(1/(s.r2*s.r2))/(D/2/P0['w']*(1+P['w']/P0['w']))
    def full(s,S):
        n=len(S);return [[S[min(i,j)][max(i,j)] for j in range(n)] for i in range(n)]
    def R(s,k):return (s.p if k==1 else s.r2)
    def coef(s,x,n):
        return [x[i] for i in range(n)] if isinstance(x,arb_series) else [A(x)]+[A(0)]*(n-1)
    def quad(s,k,ac,v,v1=None):   # ac 에서 2v.d-v'Sv 의 다항식 계수 (정확한 전개)
        n=2*s.deg+3;old=ctx.cap;ctx.cap=n
        x=arb_series([ac,1]);S,d,_=s.mat(k,x);N=len(d);V=[arb_series([v[i],v1[i] if v1 else 0]) for i in range(N)]
        q=arb_series([0])
        for i in range(N):
            q=q+2*V[i]*d[i]-V[i]*V[i]*S[i][i]
            for j in range(i+1,N):q=q-2*V[i]*V[j]*S[i][j]
        c=s.coef(q,n);ctx.cap=old;return c
    def logu(s,k,a):   # 상한: log(2a^2 g)
        _,_,g=s.mat(k,a);up=A((2*a*a*g).abs_upper());return up.log()/2 if g>0 else None
    def far(s,k,x,y):   # [x,y] 에서 L<0 ?
        c=A(((x+y)/2).mid());b=ball(x,y);dl=A(0,((y-x)/2).abs_upper());lu=s.logu(k,b)
        if lu is None:return False
        for ref in [c]+([A(1)/1000,A(1)/200,A(1)/50] if c<A(1)/50 else []):   # a->0 에서는 v 를 떨어진 점에서
            S,d,_=s.mat(k,ref)
            try:v=[A(z.mid()) for z in solve(s.full(S),[d])[0]]
            except ZeroDivisionError:continue
            if not all(z.is_finite() for z in v):continue
            if ref is not c:sc=A((50/dot(d,v)).mid());v=[A((sc*z).mid()) for z in v]   # 크기를 줄여 2v.d 가 100 정도
            co=s.quad(k,c,v);q=A(0)
            for z in reversed(co):q=q*dl+z
            if bool(lu-q+(s.q1 if k==1 else s.Q1)<0):return True
        return False
    def mid(s,k,e0,n=64):
        a0=(s.R(k)/2).sqrt();x=arb_series([a0,1]);S,d,g=s.mat(k,x);S=s.full(S);v=solve(S,[d])[0];v0=[z[0] for z in v];v1=[A(z[1].mid()) for z in v]
        co=s.quad(k,a0,v0,v1);Lg=(2*x*x*g).log()/2;F0=Lg[0]-co[0]+(s.q1 if k==1 else s.Q1);F1=Lg[1]-co[1];assert F0.contains(0) and F1.contains(0) and F0.rad()<1e-30 and F1.rad()<1e-30,('F0,F1',F0,F1)
        ok=True;wo=None
        for i in range(-n,n):
            b=ball(A(i)*e0/n,A(i+1)*e0/n);q2=A(0)
            for j in range(len(co)-1,1,-1):q2=q2*b+co[j]*j*(j-1)
            y=arb_series([a0+b,1]);_,_,g=s.mat(k,y);l2=((2*y*y*g).log()/2)[2]*2;z=l2-q2
            if not z<0:ok=False
            wo=max(wo,float(z.abs_upper()) if not z<0 else float(z.mid())) if wo is not None else float(z.mid())
        return ok,'F0 %s F1 %s, 2계 최대 %.3g'%(str(F0)[:40],str(F1)[:40],wo),a0
    def run(s,k,e0):
        ok,msg,a0=s.mid(k,e0);r=s.R(k).sqrt();res=[ok]
        ev=k==1 and all(j%2==0 for j in s.s.c)   # 짝함수 혼합이면 L1(t)=L1(-t): t>=0 만. (z'=-z 는 대각 항)
        a0l,a0u=A((a0-e0).upper()),A((a0+e0).lower())
        for x,y in((A(0),a0l),(a0u,A(r.upper()))):
            if ev and x==0:continue
            st=[(x,y)];n=0;good=True
            while st:
                u,w=st.pop();n+=1
                if s.far(k,u,w):continue
                if w-u<A(10)**-7 or n>20000:good=False;msg+=' 실패 a=%.8f'%float(u.mid());break
                m=A(((u+w)/2).mid());st+=[(u,m),(m,w)]
            res.append((good,n))
        return res,msg
if __name__=='__main__':
    n,k=sys.argv[1],int(sys.argv[2]);t0=time.time();P=Pr(n)
    import ex1,numpy as np;fl=lambda x:float(x.mid());M=ex1.Mix(ex1.W[n[:4]]);_,_,P1,P2,_=ex1.conds(M,fl(P.E),fl(P.p),0.,np.array([fl(z) for z in(P.y,P.p,P.h,P.l)]))
    for q in(-.6,-.1,.3,.7) if k==1 else(-.8,-.3,.4,.9):
        w=A(q)*P.R(k);a=((P.R(k)+w)/2).sqrt();S,d,g=P.mat(k,a);v=solve(P.full(S),[d])[0];x=(2*a*a*g).log()/2-dot(d,v)+(P.q1 if k==1 else P.Q1);z=P1(fl(w)) if k==1 else P2(fl(P.p+w));assert abs(fl(x)-z)<1e-9,(q,fl(x),z);R=float(P.R(k).mid())**.5
    for f in(.08,.03,.01,.003):
        r,msg=P.run(k,A(int(R*f*10**6))/10**6);print(n,'L%d'%k,'가운데 폭 %.2g'%(R*f),r,msg,'%.0fs'%(time.time()-t0),flush=True)
        if r[0] and all(x[0] for x in r[1:]):print(' => 인증',flush=True);break
