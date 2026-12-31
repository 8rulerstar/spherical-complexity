"""정리 X 의 가정 (X0)-(X3) 구간 인증 (python-flint arb). p 는 유리수로 고정, (h,l,E,y) 의 존재는 부호 변화 (중간값 정리).
z 자료를 준 조건부 핵 (차수 둘): Phi(a,a',w)=xi(s+w)-xi(s)-e(a)e(a')w, s=aa'/p, e=xi'/sqrt(xi'(p)); u=(a/p)z+x, a=u.z, w=x.x'.
조건부 평균 m(a)=sum a_j (a/p)^j, a_j=H_j(z). G(k)=T(k)-c. dT/dl=u_z (c_l=0, k=p 에서). L1'(0)=L2'(p)=0 은 식으로, 그 근방은 2계 미분<0 으로."""
import sys,time
from flint import arb,arb_series,ctx,fmpq
ctx.prec=220;ctx.cap=3
A=arb;half=A(1)/2
def lt0(x):return bool(x<0)
PAD=A(10)**-55   # 가운데 점의 반올림 (약 1e-66) 으로 끝점이 빠지지 않게 반지름을 늘린다
def ball(a,b):return A(((a+b)/2).mid(),(((b-a)/2).abs_upper()+PAD).upper())
def dot(u,v):
    s=0
    for x,y in zip(u,v):s=s+x*y
    return s
def solve(S,R):   # S 대칭 (양정부호), R: 우변 목록. 피벗 없는 소거
    n=len(S);M=[list(S[i])+[r[i] for r in R] for i in range(n)];m=len(R)
    for i in range(n):
        for j in range(i+1,n):
            f=M[j][i]/M[i][i];M[j]=[M[j][c]-f*M[i][c] if c>i else A(0) for c in range(n+m)]
    X=[[None]*n for _ in R]
    for q in range(m):
        for i in range(n-1,-1,-1):
            t=M[i][n+q]
            for j in range(i+1,n):t=t-M[i][j]*X[q][j]
            X[q][i]=t/M[i][i]
    return X
class Cx:
    def __init__(s,C,p):
        N=sum(k*a for k,a in C.items());s.c={k:a/N for k,a in C.items()};s.p=p;s.sp=p.sqrt();s.X=s.f(0,A(1));s.B=s.f(2,A(1));s.v=s.f(2,p);s.Ap=s.f(1,p)
        X,B=s.X,s.B;s.Eb=(1+X*(B-1))/B.sqrt()
    def f(s,j,q):
        r=A(0)
        for k,a in s.c.items():
            if k<j:continue
            w=a
            for i in range(j):w=w*(k-i)
            r=r+w*q**(k-j)
        return r
    def e(s,a,d=0):return s.f(1+d,a)/s.Ap.sqrt()
    # --- z 자료
    def cinv(s):
        a,b,d=s.f(0,s.p),s.sp*s.Ap,s.Ap+s.p*s.v;D=a*d-b*b;return d/D,-b/D,a/D
    def ground(s):   # t: mu=1/t+vt, c_l=0 -> h, c=0 의 부호 변화
        i0,i1,i2=s.cinv()
        def g(t):
            mu=1/t+s.v*t;l=s.sp*mu;h=(t/s.sp-i2*l)/i1;return half+s.v*t*t/2-t.log()+(s.p/s.Ap).log()/2-(i0*h*h+2*i1*h*l+i2*l*l)/2,h,l
        hi=1/s.v.sqrt();N=4000;pr=None
        for j in range(1,N):
            t=hi*A(j)/N;c=g(t)[0];assert c>0 or c<0,"부호 미정";sg=1 if c>0 else -1
            if pr is not None and pr[1]!=sg and g(t)[1]>0:break
            pr=(t,sg)
        a,b,sa=pr[0],t,pr[1]
        for _ in range(170):
            m=A(((a+b)/2).mid());c=g(m)[0]
            if not(c>0 or c<0):break
            if (1 if c>0 else -1)==sa:a=m
            else:b=m
        t=ball(a,b);_,h,l=g(t);return t,h,l
    def cval(s,h,l,t):i0,i1,i2=s.cinv();return half+s.v*t*t/2-t.log()+(s.p/s.Ap).log()/2-(i0*h*h+2*i1*h*l+i2*l*l)/2
    def split(s,h,l):   # a_j
        k1,k2=sorted(s.c);a2=(l*s.sp-k1*h)/(k2-k1);return {k1:h-a2,k2:a2}
    def mean(s,aj,a):return sum((v*(a/s.p)**k for k,v in aj.items()),A(0)),s.sp*sum((v*k/s.p*(a/s.p)**(k-1) for k,v in aj.items()),A(0))
    def ph(s,a,w):   # Phi 와 미분 (a=a')
        S=a*a/s.p;q=S+w;f0,f1,f2=(s.f(j,q) for j in range(3));e,e1=s.e(a),s.e(a,1);g1=f1-s.f(1,S)
        return dict(o=f0-s.f(0,S)-e*e*w,a=a/s.p*g1-e*e1*w,aa=g1/s.p+a*a/s.p**2*(f2-s.f(2,S))-e1*e1*w,w=f1-e*e,aw=a/s.p*f2-e*e1,ww=f2)
    def S1(s,k):
        r2=1-k*k/s.p;r=r2.sqrt();P=s.ph(k,r2);return r2,r,P,[[P['o'],s.sp*P['a'],P['w']*r],[s.sp*P['a'],s.p*P['aa'],s.sp*P['aw']*r],[P['w']*r,s.sp*P['aw']*r,P['w']+P['ww']*r2]]
    def Gk(s,k,aj,E,y,ty):
        r2,r,P,S=s.S1(k);m,m1=s.mean(aj,k);d=[E-m,y*k/s.sp-m1,y*r];u=solve(S,[d])[0]
        return half+r2.log()/2-P['w'].log()/2+(s.B*ty*ty/2-ty.log())-dot(d,u)/2,u
    def Ey(s,aj,y0,dy):   # u_z=0 -> E(y), T_k=0 의 부호 변화
        def g(y):
            _,_,_,S=s.S1(s.p);m,m1=s.mean(aj,s.p);r=(1-s.p).sqrt();U=solve(S,[[A(1),A(0),A(0)],[A(0),y*s.sp-m1,y*r]]);E=m-U[1][1]/U[0][1]
            ty=(y-(y*y-4*s.B).sqrt())/(2*s.B);G,_=s.Gk(arb_series([s.p,1]),{k:arb_series([v]) for k,v in aj.items()},E,y,ty);return G[1],E,ty
        a,b=y0-dy,y0+dy;ga,gb=g(a)[0],g(b)[0];assert (ga<0 and gb>0) or (ga>0 and gb<0),('T_k 부호',ga,gb)
        sa=bool(ga>0)
        for _ in range(170):
            m=A(((a+b)/2).mid());c=g(m)[0]
            if not(c>0 or c<0):break
            if bool(c>0)==sa:a=m
            else:b=m
        y=ball(a,b);_,E,ty=g(y);return y,E,ty
    # --- L1, L2 (공통: 대칭 구역만 표적이 0 이 아니다)
    def L1(s,t,h,l,q1,far):
        p=s.p;f=[s.f(j,p) for j in range(3)];g=[s.f(j,t) for j in range(3)];al=((p+t)/2).sqrt();D=2*s.dd(1,p,t);ls=l/s.sp
        S=[[f[0]+g[0],al*(f[1]+g[1]),f[1]-g[1]],[al*(f[1]+g[1]),f[1]+g[1]+(p+t)/2*(f[2]+g[2]),al*(f[2]-g[2])],[f[1]-g[1],al*(f[2]-g[2]),D+f[2]+g[2]]]
        d=[h,ls*al,ls];u=solve(S,[d])[0]
        lg=((1+t/p)/p/(s.dd(1,p,t)/f[1]*(1+g[1]/f[1])));return s.lgu(lg,far)/2-dot(d,u)+q1
    def dd(s,j,x,t):   # (f_j(x)-f_j(t))/(x-t)
        r=A(0)
        for k,a in s.c.items():
            if k<=j:continue
            w=a
            for i in range(j):w=w*(k-i)
            n=k-j;z=A(0)
            for i in range(n):z=z*t+x**i   # sum x^i t^(n-1-i)
            r=r+w*z
        return r
    def lgu(s,x,far):
        if not far or x>0:return x.log()
        return A(x.abs_upper()).log()+A(0,1)*0   # 0 을 품으면 위쪽 끝만 (상한으로만 사용)
    def L2(s,w,E,y,m,m1,Q1,far):
        r2=1-s.p;P0=s.ph(s.p,r2);P=s.ph2(w);al=((r2+w)/2).sqrt();sp=s.sp;D=2*s.dd(1,A(1),s.p+w)
        S=[[P0['o']+P['o'],sp*(P0['a']+P['a']),al*(P0['w']+P['w']),P0['w']-P['w']],[None,s.p*(P0['aa']+P['aa']),sp*al*(P0['aw']+P['aw']),sp*(P0['aw']-P['aw'])],
           [None,None,P0['w']+P['w']+(r2+w)/2*(P0['ww']+P['ww']),al*(P0['ww']-P['ww'])],[None,None,None,D+P0['ww']+P['ww']]]
        for i in range(4):
            for j in range(i):S[i][j]=S[j][i]
        d=[E-m,y*sp-m1,y*al,y];u=solve(S,[d])[0];rat=(1+w/r2)/r2/(s.dd(1,A(1),s.p+w)/P0['w']*(1+P['w']/P0['w']))
        return s.lgu(rat,far)/2-dot(d,u)+Q1
    def ph2(s,w):return s.ph(s.p if not isinstance(w,arb_series) else arb_series([s.p]),w)
def cover(fn,a,b,name,dmin=1e-7):   # fn(ball)<0 을 [a,b] 에서
    st=[(a,b)];n=0
    while st:
        x,y=st.pop();n+=1
        try:ok=lt0(fn(ball(x,y)))
        except (ZeroDivisionError,ValueError):ok=False
        if ok:continue
        if y-x<dmin:return False,n,(float(x.mid()),str(fn(ball(x,y)))[:60])
        m=A(((x+y)/2).mid());st+=[(x,m),(m,y)]
    return True,n,None
