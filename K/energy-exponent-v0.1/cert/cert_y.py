"""정리 Y (에너지만 고정) 의 가정 (X0)-(X2),(Y3) 구간 인증. y 는 자유.
닫힌 식 (원고 3절): lam=l/sqrt p, g=(lam+sqrt(lam^2-4v))/2, u=g/(1-a), m=(1-p)u=Theta_B'(y), y=1/m+Bm, s=1/(m(1-a)), beta=s-u.
y 자유의 쌍대: Theta_B(y)-y^2/4B 는 오목 -> 접선 kap*y+const, kap=t/2-1/(2Bt)<=0 (0<t<=1/sqrt B). y^2/4B 는 S~=S+S_y S_y'/(B-1) 로 넣는다 (S~^{-1}=S^{-1}-ee'/2B).
p 는 공이어도 된다 (그 안의 모든 p 에 대해 성립)."""
import sys,time;from cert_x3 import *;import numpy as np
from scipy.optimize import minimize,minimize_scalar
class Y(Q):
    def __init__(s,C,p):
        s.s=o=Cx(C,p);s.p=p;s.deg=max(C);s.t,s.h,s.l=o.ground();s.aj=o.split(s.h,s.l);v,a,B=o.v,o.Ap,o.B
        la=s.l/o.sp;g=(la+(la*la-4*v).sqrt())/2;u=g/(1-a);m=(1-p)*u;assert m<1/B.sqrt() and m>0,'T_y=0 가지 아님';s.ty=m;s.y=1/m+B*m;s.beta=1/(m*(1-a))-u
        Dp=m+s.beta*(1-p);s.E=s.h+s.beta*(o.X-o.f(0,p))+m-a*Dp
        s.m,s.m1=o.mean(s.aj,p);i0,i1,i2=o.cinv();h,l=s.h,s.l;s.q1=i0*h*h+2*i1*h*l+i2*l*l
        _,r,_,S=o.S1(p);d=[s.E-s.m,s.y*o.sp-s.m1,s.y*r];s.u=solve(S,[d])[0];s.Q1=dot(d,s.u);s.r2=1-p;s.P0=o.ph(p,s.r2);s.T=((Dp/m).log()-s.beta*(s.E-s.h))/2
    def St(s,k):
        S=s.SM(k);c=1/(s.s.B-1);return [[S[i][j]+S[i][1]*S[j][1]*c for j in range(6)] for i in range(6)]
    def cy(s,t):   # (kap, 1+const)
        B=s.s.B;y=1/t+B*t;k=t/2-1/(2*B*t);return k,1+B*t*t/2-t.log()-y*y/(4*B)-k*y
    def pre(s,k):r2=s.p-k*k;f1=s.s.f(1,k);return (r2/(s.s.Ap-f1*f1)).log()/2
    def tB(s,y):B=s.s.B;return (y-(y*y-4*B).sqrt())/(2*B)
    def kkt4(s,k,x):
        h,l,lam,y=x;o=s.s;sp=o.sp;S=s.SM(k);v=solve(S,[[s.E,y,A(0),h,l*k/sp,l*(s.p-k*k)/sp]])[0];t=s.tV(l/sp);i0,i1,i2=o.cinv();ty=s.tB(y)
        return [-v[3]-lam*(i0*h+i1*l),t/sp-v[4]*k/sp-v[5]*(s.p-k*k)/sp+lam*(t/sp-i1*h-i2*l),o.cval(h,l,t),ty-v[1]],v,t,ty
    def sol4(s,k,x):
        x=[A(z.mid()) for z in x];e=A(10)**-25;n=4
        for it in range(40):
            F=s.kkt4(k,x)[0];J=[[None]*n for _ in range(n)]
            for j in range(n):
                y=list(x);y[j]=y[j]+e;G=s.kkt4(k,y)[0]
                for i in range(n):J[i][j]=(G[i]-F[i])/e
            JT=[[sum((J[q][i]*J[q][j] for q in range(n)),A(0)) for j in range(n)] for i in range(n)];b=[sum((J[q][i]*F[q] for q in range(n)),A(0)) for i in range(n)]
            st=solve(JT,[b])[0];x=[A((x[i]-st[i]).mid()) for i in range(n)]
            if all(abs(float(z.mid()))<1e-20 for z in st):break
        return x
    def bd(s,k,v,lam,t,ty,ka=0):   # v[1] 은 쓰지 않는다 (ty 로 정해짐)
        o=s.s;p=s.p;sp=o.sp;r2=p-k*k;S=s.St(k);V=o.v;g=-1-t.log()-V*t*t/2;Ap=o.Ap;kap,cs=s.cy(ty);v=[v[0],kap]+list(v[2:])
        uh=-v[3]/lam;ul=((1+lam)*t/sp-v[4]*k/sp-v[5]*r2/sp-ka)/lam;q=A(0)
        for i in range(6):
            for j in range(6):q=q+v[i]*v[j]*S[i][j]
        a,b,d=o.f(0,p),sp*Ap,Ap+p*V;qc=uh*uh*a+2*uh*ul*b+ul*ul*d
        return cs+s.pre(k)+lam*(half+(p/Ap).log()/2)+(1+lam)*g-v[0]*s.E+q/2+lam*qc/2+ka*2*(p*V).sqrt()
    def prep(s):
        f=lambda z:float(z.mid());s.fl=dict(p=f(s.p),sp=f(s.s.sp),V=f(s.s.v),B=f(s.s.B),E=f(s.E),Ap=f(s.s.Ap),C=np.array([[f(s.s.cinv()[i+j]) for i in(0,1)] for j in(0,1)]));s.x0=np.array([f(s.y),f(s.h),f(s.l)])
    def dual(s,c):
        d=s.fl;p,sp,V,B,E=d['p'],d['sp'],d['V'],d['B'],d['E'];k=float(c.mid());Si=np.array([[float(z.mid()) for z in r] for r in s.inv(s.SM(A(c.mid())))]);P=np.zeros((6,3));P[1,0]=1;P[3,1]=1;P[4,2]=k/sp;P[5,2]=(p-k*k)/sp
        d0=np.array([E,0,0,0,0,0.]);Q0=P.T@Si@P;L=P.T@Si@d0;le=2*sp*V**.5;cc=.5+.5*np.log(p/d['Ap']);c0=d0@Si@d0
        def tt(x,V):return (x-max(x*x-4*V,0)**.5)/2/V if x>2*V**.5 else x/2/V
        def th(x,V):return V*tt(x,V)**2/2-np.log(tt(x,V)) if x>2*V**.5 else x*x/4/V-.5+.5*np.log(V)
        def dt(x,V):return .5/V*(1-x/max(x*x-4*V,1e-30)**.5) if x>2*V**.5 else .5/V
        def inner(la):
            M=Q0.copy();M[1:,1:]+=la*d['C'];x=s.x0.copy();f=lambda x:th(x[0],B)+(1+la)*th(x[2]/sp,V)-.5*x@M@x-L@x;fx=f(x)
            for it in range(80):
                g=np.array([tt(x[0],B),0,(1+la)*tt(x[2]/sp,V)/sp])-M@x-L;H=-M+np.diag([dt(x[0],B),0,(1+la)*dt(max(x[2]/sp,2*V**.5*(1+1e-12)),V)/sp**2]);act=x[2]<=le*(1+1e-14) and g[2]<=0
                I=[0,1] if act else [0,1,2];st=np.zeros(3);st[I]=np.linalg.solve(H[np.ix_(I,I)],-g[I]);a=1.
                while a>1e-9:
                    y=x+a*st;y[2]=max(y[2],le);fy=f(y)
                    if fy>=fx-1e-16:break
                    a/=2
                dx=np.abs(y-x).max();x,fx=y,fy
                if dx<1e-14:break
            return x,g[2] if act else 0.,fx+la*cc-.5*c0,g
        m=minimize_scalar(lambda z:inner(np.exp(z))[2],bounds=(-5,5),method='bounded',options=dict(xatol=1e-9));la=np.exp(m.x);x,ka,_,_=inner(la);v=Si@(d0+P@x)
        cl=lambda t,W:min(t,float((1/W.sqrt()).lower())*(1-1e-13));return [A(float(z)) for z in v],A(float(la)),A(cl(tt(x[2]/sp,V),s.s.v)),A(cl(tt(x[0],B),s.s.B) if x[0]>2*B**.5 else cl(9,s.s.B)),A(float(min(ka,0)))
    def Y3(s,k1,k2,e0,n=64,wmin=1e-8,cmax=6000):
        p=s.p;pm=A(p.mid());lam0=s.lam0();x0=[s.h,s.l,lam0,s.y];_,v0,_,_=s.kkt4(p,x0)
        r=Y.__new__(Y);r.__dict__=dict(s.__dict__) ;e=A(10)**-15
        mids=s if p.rad()==0 else Y(s.C,pm);xm0=[mids.h,mids.l,mids.lam0(),mids.y];_,vp,tp,yp=mids.kkt4(pm+e,mids.sol4(pm+e,xm0));_,vm,tm,ym=mids.kkt4(pm-e,mids.sol4(pm-e,xm0));xx=(mids.sol4(pm+e,xm0),mids.sol4(pm-e,xm0))
        D=lambda a,b:A(((a-b)/(2*e)).mid());v1=[D(a,b) for a,b in zip(vp,vm)];l1=D(xx[0][2],xx[1][2]);t1=D(tp,tm);w1=D(yp,ym)
        def Bd(dl):return s.bd(arb_series([p+dl,1]),[arb_series([v0[i]+v1[i]*dl,v1[i]]) for i in range(6)],arb_series([lam0+l1*dl,l1]),arb_series([s.t+t1*dl,t1]),arb_series([s.ty+w1*dl,w1]))
        b=Bd(A(0));z0=b[0]-s.T;ok=bool(z0.contains(0) and b[1].contains(0));wo=-9
        ok&=bool(lam0-abs(l1)*e0>0) and bool(s.t+abs(t1)*e0<1/s.s.v.sqrt()) and bool(s.ty+abs(w1)*e0<1/s.s.B.sqrt())
        for i in range(-n,n):
            z=Bd(ball(A(i)*e0/n,A(i+1)*e0/n))[2]*2;ok&=bool(z<0);wo=max(wo,float(z.mid())+float(z.rad()) if z.is_finite() else 99)
        res=[(ok,'0계 %s 1계 %s 2계<= %.2f'%(str(z0)[:16],str(b[1])[:16],wo))]
        for x,y in((k1,p-e0),(p+e0,k2)):
            x,y=A(x.lower()) if x is k1 else A(x.lower()),A(y.upper());st=[(x,y)];cnt=0;good=True;left=bool(y<=p)
            while st:
                u,w=st.pop();cnt+=1;c=A(((u+w)/2).mid());hit=False
                try:
                    v,la,t,ty,ka=s.dual(c)
                    b0=s.bd(arb_series([c,1]),v,la,t,ty,ka);b2=s.bd(arb_series([ball(u,w),1]),v,la,t,ty,ka)[2];dl=A(0,((w-u)/2).abs_upper());hit=bool(b0[0]+b0[1]*dl+b2*dl*dl<s.T)
                except (ZeroDivisionError,ValueError,np.linalg.LinAlgError):pass
                if hit:continue
                if w-u<wmin or cnt>cmax:good=False;fail='실패 k-p=%.6f 값 %s'%(float((c-pm).mid()),str(b0[0]-s.T)[:24]);break
                st+=[(c,w),(u,c)] if left else [(u,c),(c,w)]
            res.append((good,cnt)+(() if good else (fail,)))
        return res
    def edge(s,k,sg):
        p=s.p;r2=p-k*k;sp=s.s.sp;S=s.St(k);lim=1/s.s.v.sqrt();lB=1/s.s.B.sqrt();pr=s.pre(k);f=lambda z:float(z.mid());SF=np.array([[f(z) for z in r] for r in S]);B=f(s.s.B);V=f(s.s.v)
        def val(x,kap,cs,S,r2,sp,k,pr,V,E,log,N):
            nu,t=x[3],x[4];v=[x[0],kap,x[2],0,-nu*r2/sp/r2*r2/r2,t/r2+nu*k/sp/r2] if False else [x[0],kap,x[2],0,-nu*r2/sp,t/r2+nu*k/sp];q=0
            for i in range(6):
                for j in range(6):q=q+v[i]*v[j]*S[i][j]
            return cs+pr-1-log(t)-V*t*t/2-v[0]*E+q/2
        def ff(x):
            t=x[1];y=1/t+B*t;ka=t/2-1/(2*B*t);return val(x,ka,1+B*t*t/2-np.log(t)-y*y/4/B-ka*y,SF,f(r2),f(sp),f(k),f(pr),V,f(s.E),np.log,0)
        best=None
        for n0 in(.5,5.):
            for tt in(.5,.95):
                m=minimize(ff,[1.,.9*f(lB),0.,-sg*n0,tt*f(lim)],method='L-BFGS-B',bounds=[(None,None),(1e-4,f(lB)*(1-1e-9)),(None,None),(0,None) if sg<0 else (None,0),(1e-4,f(lim)*(1-1e-9))],options=dict(maxiter=5000,ftol=1e-15,gtol=1e-10))
                if best is None or m.fun<best.fun:best=m
        x=[A(float(z)) for z in best.x];assert (x[3]>=0 if sg<0 else x[3]<=0) and x[4]<=lim and x[4]>0 and x[1]>0 and x[1]<=lB
        ka,cs=s.cy(x[1]);return val(x,ka,cs,S,r2,sp,k,pr,s.s.v,s.E,lambda t:t.log(),1)
def num(t):a,b=(t.split('.')+[''])[:2];sg=-1 if t[0]=='-' else 1;return sg*(A(abs(int(a or 0)))+(A(int(b))/A(10)**len(b) if b else 0))
MIX={'4+40_.15':{4:A(1),40:A(15)/100},'3+16':{3:A(1),16:A(1)/16}}
def certify(C,p,k1,k2,parts='012U',fr=(.03,.01,.003,.001),fe=('0.0005','0.0001','0.00002'),say=lambda x:print(x,flush=True)):
    t0=time.time();P=Y(C,p);P.C=C;T=P.T;fl=lambda z:float(z.mid());o=P.s;ok=True;tm=lambda:' %.0fs'%(time.time()-t0)
    if '0' in parts:
        Sg,st=P.extra();B=o.B;g=bool(T>0) and bool(P.y>2*B.sqrt()) and bool(P.l>2*(p*o.v).sqrt()) and bool(st<0) and bool(T<Sg);ok&=g   # Sigma(E,y)<=Sigma(E)
        say('X0 %s p %s E/Eb %.8f T %.10f y/edge %.6f s_tau %.3f Sigma(E,y) %.7f 반경 T %.0e E %.0e'%('인증' if g else '실패',str(p)[:24],fl(P.E/o.Eb),fl(T),fl(P.y/2/B.sqrt()),fl(st),fl(Sg),float(T.rad()),float(P.E.rad()))+tm())
    for k in(1,2):
        if str(k) not in parts:continue
        R=fl(P.R(k))**.5
        for f in fr:
            a=P.mid(k,A(int(R*f*10**7))/10**7)
            if a[0]:break
        g=a[0]
        if g:r,msg=P.run(k,A(int(R*f*10**7))/10**7);g=r[0] and all(x[0] for x in r[1:])
        else:r,msg='',a[1]
        ok&=bool(g);say('L%d %s 폭 %g %s %s'%(k,'인증' if g else '실패',f,r,msg[-150:])+tm())
    if 'U' in parts:
        P.prep();e1,e2=P.edge(k1,-1),P.edge(k2,1);g=bool(e1<=T) and bool(e2<=T);ok&=g;say('U12 %s 띠 [%+.4f,%+.4f] U1-T %+.2e U2-T %+.2e'%('인증' if g else '실패',fl(k1-p),fl(k2-p),fl(e1-T),fl(e2-T))+tm())
        for e in fe:
            r=P.Y3(k1,k2,num(e));g=all(z[0] for z in r);say('U0 %s 폭 %s %s'%('인증' if g else '실패',e,r)+tm())
            if g or r[0][0]:break
        ok&=bool(g)
    return ok
if __name__=='__main__':
    p=num(sys.argv[2]);rad=num(sys.argv[6]) if len(sys.argv)>6 else A(0);p=A(p.mid(),rad) if len(sys.argv)>6 else p;k=num(sys.argv[3]),num(sys.argv[4]);certify(MIX[sys.argv[1]],p,A(p.mid())+k[0],A(p.mid())+k[1],sys.argv[5] if len(sys.argv)>5 else '012U')
