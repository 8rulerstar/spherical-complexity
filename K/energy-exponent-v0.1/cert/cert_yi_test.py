"""cert_yi 자체 점검: 무작위 공 안의 무작위 p 에서 cert_y 로 새로 푼 값이 가둠 안에 드는가, 0계/1계 항등식, 음성 대조."""
import random;from cert_yi import *
from u12_ref import prim
seed=int(sys.argv[1]);random.seed(seed);a_,b_,c_,PL,PR=[(4,40,'0.15',.8915,.9097),(3,40,'0.15',.8324,.8663),(4,60,'0.12',.905,.923),(3,30,'0.15',.835,.86)][seed%4]
C={a_:A(1),b_:num(c_)};r=num('0.00002') if seed<8 else num('0.00005')   # seed>=8: 큰 공 (2계, 나머지항이 드러나게)
bad=0;n=0;t0=time.time()
def chk(name,ok):
    global bad,n
    n+=1
    if not ok:bad+=1;print('어긋남',name)
while time.time()-t0<22:
    p0=A(random.uniform(PL,PR));b=Box(C,p0,r);v={k:b.vsolve(f) for k,f in(('U0',b.su0),('L1',b.sL(1)),('L2',b.sL(2)))}
    p=A(float(p0.mid())+random.uniform(-1,1)*float(r.mid())*.999);ctx.cap=3;y=Y(C,p);y.C=C
    for z in FLD:chk(z,b.B.__dict__[z][0].contains(A(getattr(y,z).mid())))
    k=y.p;sp=y.s.sp;w=solve(y.SM(k),[[y.E,y.y,A(0),y.h,y.l*k/sp,A(y.l*(p-k*k)/sp)]])[0];[chk('v0',a.contains(A(c.mid()))) for a,c in zip(v['U0'],w)]
    for q in(1,2):
        S,d,_=y.mat(q,(y.R(q)/2).sqrt());w=solve(y.full(S),[d])[0];[chk('L%d v'%q,a.contains(A(c.mid()))) for a,c in zip(v['L%d'%q],w)]
    # 0계, 1계 (임의의 기울기에서)
    x0=[y.h,y.l,y.lam0(),y.y];_,v0,t,ty=y.kkt4(p,x0);g=[A(random.uniform(-3,3)) for _ in range(9)];S=lambda a,b:arb_series([a,b])
    f=y.bd(arb_series([p,1]),[S(v0[i],g[i]) for i in range(6)],S(x0[2],g[6]),S(y.t,g[7]),S(y.ty,g[8]));chk('U0 0계',(f[0]-y.T).contains(0) and (f[0]-y.T).rad()<1e-30);chk('U0 1계',f[1].contains(0) and f[1].rad()<1e-28)
    b.b.prep()
    for _ in range(4):   # 방향 급수 가둠
        c=A(random.uniform(-.07,.02));e=A(random.choice([1e-3,1e-4]));V=b.b.dual(A((b.p0+c).mid()));up=b.dirval(lambda q,z:q.bd(q.p+z,*V)-q.T,c,e);kk=c+A(random.uniform(-1,1))*e
        val=y.bd(y.p+kk,*V)-y.T;chk('dirval U0',bool(val<=up.upper()))
        u=random.uniform(.05,.9);w=u+random.choice([1e-2,1e-3]);q=random.choice([1,2]);R=y.R(q).sqrt();zz=A((u+w)/2);S_,d,_=b.b.mat(q,b.b.R(q).sqrt()*zz);vv=[A(z.mid()) for z in solve(b.b.full(S_),[d])[0]]
        up=b.Lval(q,vv,A(u),A(w));z=A(random.uniform(u,w));S_,d,g_=y.mat(q,R*z);S_=y.full(S_);qq=2*dot(vv,d)-sum((vv[i]*vv[j]*S_[i][j] for i in range(len(d)) for j in range(len(d))),A(0))
        val=(2*z*z*R*R*g_).log()/2-qq+(y.q1 if q==1 else y.Q1);chk('dirval L%d'%q,bool(val<=up.upper()))
# 덮음: 통과한 구간의 합집합이 [x,y] 를 빈틈없이 덮는가 (통과 판정을 가로챈다)
ctx.cap=3;b=Box(C,A((PL+PR)/2),r);got=[];L0,D0=b.Lval,b.dirval
def Lv(k,v,u,w):
    z=L0(k,v,u,w)
    if z<0:got.append((float(u.mid()),float(w.mid())))
    return z
b.Lval=Lv;ev=all(j%2==0 for j in C)
def cov(x,y):
    g=sorted(got);e=x
    for u,w in g:
        if u>e+1e-12:return False
        e=max(e,w)
    return bool(g) and g[0][0]<=x+1e-12 and e>=y-1e-12
z0=.5**.5
for k,x,y in((1,z0+.02,1.),(2,0.,z0-.02),(2,z0+.02,1.))+(() if ev else ((1,0.,z0-.02),)):
    got.clear();q=b.farL(k,A(x),A(y));chk('farL 덮음 %d'%k,(not q[0]) or cov(x,y))
def Dv(fn,c,e):
    z=D0(fn,c,e)
    if z<0:got.append((float((c-e).mid()),float((c+e).mid())))
    return z
b.dirval=Dv
for x,y,left in((-.04,-.0008,True),(.0008,.015,False)):
    got.clear();q=b.farU(A(x),A(y),left);chk('farU 덮음',(not q[0]) or cov(x,y))
b.dirval=D0
# z=0 근처의 넓은 구간, 띠 경계와 정의의 대조, s_tau
rg=np.random.default_rng(seed);y=b.b;f=lambda z:float(z.mid())
for q in((2,) if ev else (1,2)):   # 짝함수면 L1 은 t>=0 만 쓴다
    for w in(.02,.05):
        zz=A(w)/2;R=y.R(q).sqrt();S_,d,_=y.mat(q,R*zz);vv=[A(z.mid()) for z in solve(y.full(S_),[d])[0]];up=b.Lval(q,vv,A(w)/1000,A(w))
        for zt in(w*.3,w*.7,w*.999):
            S_,d,g_=y.mat(q,R*A(zt));S_=y.full(S_);qq=2*dot(vv,d)-sum((vv[i]*vv[j]*S_[i][j] for i in range(len(d)) for j in range(len(d))),A(0));val=(2*A(zt)**2*R*R*g_).log()/2-qq+(y.q1 if q==1 else y.Q1);chk('넓은 L%d'%q,bool(val<=up.upper()))
for kap,sg in((-.03,-1),(.01,1)):
    x0=np.array([f(y.y),f(y.h),f(y.l),0]);P=prim({k:f(v) for k,v in y.s.c.items()},f(y.p),f(y.p)+kap,f(y.E),sg,[x0*(1+.1*rg.normal(size=4))+np.array([0,0,0,sg*.2*rg.random()]) for _ in range(8)],f(y.h))-f(y.T)
    chk('edgeU',P<=float(b.edgeU(A(int(kap*1000))/1000,sg).upper())+1e-7)
B_,p_=f(y.s.B),f(y.p);X1=f(y.s.f(1,y.p));X2=f(y.s.f(2,y.p));X3=f(y.s.f(3,y.p));r2=p_-p_*p_
# s_tau (원고 식 (4.1) 을 부동소수점으로)
st=b.scal()[1];v6=solve(y.SM(y.p),[[y.E,y.y,A(0),y.h,y.l*y.p/y.s.sp,A((y.l*(y.p-y.p*y.p)/y.s.sp))]])[0];ref=f(v6[3])*X2*r2+f(v6[4])*X3*r2+2*f(v6[5])*X2*r2-f(y.y)+f(y.ty)*(B_-X2**2*r2/(X1-X1**2));chk('s_tau',abs(ref-f(st))<1e-2*abs(ref) and ref<0)
# check 를 통째로 돌려 통과한 구간의 합집합을 본다 (Box.L, farU 가 빠뜨린 범위를 잡는다)
acc={1:[],2:[],'U':[]};lo_,do_,fo_=Box.Lval,Box.dirval,Box.farU;on=[0]
def Lv2(s,k,v,u,w):
    z=lo_(s,k,v,u,w)
    if z<0:acc[k].append((float(u.mid()),float(w.mid())))
    return z
def dv2(s,fn,c,e):
    z=do_(s,fn,c,e)
    if on[0] and z<0:acc['U'].append((float((c-e).mid()),float((c+e).mid())))
    return z
def fU2(s,*a,**k):on[0]=1;z=fo_(s,*a,**k);on[0]=0;return z
Box.Lval,Box.dirval,Box.farU=Lv2,dv2,fU2;okc,rec=check(C,A((PL+PR)/2),num('0.000008'));Box.Lval,Box.dirval,Box.farU=lo_,do_,fo_;chk('check 통과',okc)
def cov2(g,x,y):
    e=x
    for u,w in sorted(g):
        if u>e+1e-9 and e<y:return False
        e=max(e,w)
    return e>=y-1e-9
if okc:
    for k in(1,2):
        e=float(rec['L%d'%k].split()[1]);chk('check L%d 오른쪽'%k,cov2([g for g in acc[k] if g[1]>z0],z0+e,1.))
        if not(k==1 and ev):chk('check L%d 왼쪽'%k,cov2(acc[k],0.,z0-e))
    e=float(rec['U0'].split()[1]);k1,k2=(float(z) for z in rec['U12'].split()[1:]);chk('check U 왼쪽',cov2(acc['U'],k1,-e));chk('check U 오른쪽',cov2([g for g in acc['U'] if g[1]>0],e,k2))
# edgeU 의 mu 승수가 켜지는 점 (4+40, .1, p=.926): 원문제와 1e-5 안에서 같아야 한다
ctx.cap=3;be=Box({4:A(1),40:num('0.1')},num('0.926'),num('0.000001'));ye=be.b
x0=np.array([f(ye.y),f(ye.h),f(ye.l),0]);P=prim({k:f(v) for k,v in ye.s.c.items()},.926,.876,f(ye.E),-1,[x0*(1+.1*rg.normal(size=4))+np.array([0,0,0,-.2*rg.random()]) for _ in range(12)],f(ye.h))-f(ye.T)
D=float(be.edgeU(A(-50)/1000,-1).upper());chk('edgeU eta 상한',P<=D+1e-7);chk('edgeU eta 빡빡함',D-P<1e-5)
# 단위 시험: 답을 아는 함수로 dirval (pp, 섞인 2계, zz) 과 taylor 의 나머지항
ctx.cap=3;p0=b.p0;R_=A(b.r);c=A(1)/10;e=A(1)/100;F=A(10)**6
for nm,g,true in(('pp',lambda o,z:F*(o.p-p0)*(o.p-p0),F*R_*R_),('섞임',lambda o,z:F*(o.p-p0)*(z-c),F*R_*e),('섞임-',lambda o,z:-F*(o.p-p0)*(z-c),F*R_*e),('zz',lambda o,z:F*(z-c)*(z-c),F*e*e),('1계',lambda o,z:F*(o.p-p0)-F*(z-c),F*(R_+e))):
    up=D0(g,c,e);chk('dirval '+nm,bool(up.upper()>=true.lower()*(1-A(10)**-12)) and bool(up<3*true))
ctx.cap=b.n;big=A(1)/10;g=lambda P:1/(arb_series([P,1])-A(1)/2)   # 0.8 +- 0.1, 나머지항이 큰 예
x=g(A(8)/10);yy=g(A(A(8)/10,big));tt=taylor(x,yy,big,2)
for q in(A(7)/10,A(9)/10,A(75)/100):chk('taylor 0',tt[0].contains(A((1/(q-A(1)/2)).mid())));chk('taylor 1',tt[1].contains(A((-1/(q-A(1)/2)**2).mid())))
print('seed',seed,(a_,b_,c_),'점검',n,'어긋남',bad)
