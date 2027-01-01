"""t3: PARITY.md 의 보조정리들을 명시 상수로 수치 점검 (증명 아님, 식의 오타 잡기용).
 보조정리 3: L1 <= Q_a^{u}(x) + C1/sg,  C1 = 4 rho a u^2 p^(b-a)/(1-rho) + 4 Ha Hg/(al p^a)     (x in (0,1) 전체)
 보조정리 4: L1 <= Ghat(K) + E4   (2b sg + 2 pi <= 1/2)
 보조정리 5: Ghat(K) = Phi(K,t') + ka0 + (la_a - la_0)(2K - la_0 - la_a)/(4V),  ka0 = -(1/2)log(1+pi) + (v-V)t^2/2 - g^2/2
 보조정리 6: Phi(K_*,t) = 0, Phi(.,tau) 의 최대 M(tau) 는 tau 에 대해 감소, M(t(1+e)) / e^2 -> -(1-w)/4, Phi_tautau < 0
인자 없음."""
from x1lib import *
import time;t0=time.time()
def Phi(V,t,Kv,tau):
    lam0=1/t+V*t;return -log(V*t*t)/2+mpf(1)/2+V*t*t/2-log(1+Kv/(V*tau))/2-Kv*tau/2-(Kv-lam0)**2/(4*V)
def Kplus(V,t,tau):
    lam0=1/t+V*t;B=2*V*tau-lam0;Cc=V*(tau-t)*(V*tau-1/t);return (-B+sqrt(B*B-4*Cc))/2
cases=[(4,'.2',641,'.95'),(4,'.6',2561,'.8'),(6,'.5',641,'.999'),(6,'.8',10241,'.8'),(8,'.5',2561,'.95'),(8,'.2',641,'.999'),(4,'.5',40961,'.6')]
print('a rho b n | L3: max (L1 - Q - C1/sg) (<=0 이어야), 격자 | L4: max (L1 - Ghat - E4) (<=0), min (L1 - Ghat)/E4 | L5 잔차 | 띠 max L1 대 M(t\')')
for a,rho,b,nt in cases:
    D=setup(a,rho,b,eps_of_n(a,rho,b,mpf(nt)),extra=80);p,al,Ha,Hg,V,t=D['p'],D['al'],D['Ha'],D['Hg'],D['V'],D['t']
    pi,pba,u2,g2=D['pi'],D['pba'],D['u2'],D['g2'];tp=Hg/(D['rho']*p**(b-1));lam_a=a*Ha/p;lam0=1/t+V*t
    assert abs(tp-t*(1+D['em']))<mpf(10)**-30 and abs(D["la"]-(1/t+D["v"]*t))<mpf(10)**-30
    C1=4*D['rho']*a*u2*pba/(1-D['rho'])+4*Ha*Hg/(al*p**a)
    w3=-mp.inf;n3=0
    sgs=[1-(mpf(i)/300)**2 for i in range(1,300)]+[exp(log(mpf('.3'))+(log(pba*mpf('1e-3'))-log(mpf('.3')))*i/400) for i in range(401)]
    for sg in sgs:
        x=sqrt(1-sg);w3=max(w3,L1(D,sg)-Qpure(a,u2,x)-C1/sg);n3+=1
    Gh=lambda Kv:-log(mpf(a-1))/2+u2/2-log(1+Kv/(V*tp))/2-Kv*tp/2-(Kv-lam_a)**2/(4*V)
    def E4(sg,Kv):
        dW=a*sg/2+4*D['rho']*b*p**(b-2)/V;em_=8*b*Hg/p+(a-1)*sg*lam_a
        return 4*b*Hg*tp/p+2*b*sg+2*pi+(dW*(Kv-lam_a)**2+2*em_*abs(Kv-lam_a))/(4*V)
    w4=-mp.inf;r4=mp.inf;w5=mpf(0);n4=0
    ka0=-log(1+pi)/2+(D['v']-V)*t*t/2-g2/2
    for i in range(601):
        sg=pba*exp(log(mpf('1e-6'))+(log(mpf('1e6'))-log(mpf('1e-6')))*i/600)
        if 2*b*sg+2*pi>mpf(1)/2:continue
        Kv=Kof(D,sg);d=L1(D,sg)-Gh(Kv);e=E4(sg,Kv);w4=max(w4,d-e);r4=min(r4,d/e);n4+=1
        w5=max(w5,abs(Gh(Kv)-Phi(V,t,Kv,tp)-ka0-(lam_a-lam0)*(2*Kv-lam0-lam_a)/(4*V)))
    ts=4*D['rho']*t**2*p**(a-2)/(1-V*t*t);lt,v=golden(lambda l:L1(D,exp(l)*pba),log(ts/4),log(ts*4),it=60)
    print(a,rho,b,nt,'| L3',mp.nstr(w3,4),n3,'| L4',mp.nstr(w4,4),mp.nstr(r4,4),n4,'| L5',mp.nstr(w5,3),'| maxL1',mp.nstr(v,8),'M',mp.nstr(Phi(V,t,Kplus(V,t,tp),tp),8),'ka0',mp.nstr(ka0,3))
print('--- 보조정리 6 (모형 함수). w = V t^2, t = 1 로 두어도 일반성을 잃지 않는다 (Phi 는 K t, tau/t, w 만의 함수).')
mp.dps=40
for w in ['.05','.2','.4','.5556','.7','.9','.98']:
    V=mpf(w);t=mpf(1);Ks=1/t-V*t;z=Phi(V,t,Ks,t);bad=0;prev=mpf(0);mono=True;tt2=mpf(0)
    taus=[t*(1+(1/sqrt(V)-1)*mpf(i)/200) for i in range(1,200)]
    for tau in taus:
        Kp=Kplus(V,t,tau);M=Phi(V,t,Kp,tau)
        if M>=prev:mono=False
        prev=M
        for j in range(0,400):
            Kv=mpf(j)/40*(1/t+V*t)
            if Phi(V,t,Kv,tau)>M+mpf(10)**-30:bad+=1
            lam_=(Kv/2)*(2*V*tau+Kv)/(tau*tau*(V*tau+Kv)**2);tt2=max(tt2,-lam_) if Kv>0 else tt2
    rat=[mp.nstr(Phi(V,t,Kplus(V,t,t*(1+mpf(e))),t*(1+mpf(e)))/mpf(e)**2/((1-V)/4),6) for e in ('1e-4','1e-2','.05','.1')]
    print('w',w,'| Phi(K_*,t) =',mp.nstr(z,3),'| Phi(0,t) =',mp.nstr(Phi(V,t,mpf(0),t),5),'| M 감소:',mono,'| Phi > M 인 점:',bad,'| M(t(1+e))/(-(1-w)e^2/4), e=1e-4,.01,.05,.1:',rat)
print('sec',round(time.time()-t0,1))
