"""(1.1)-(1.9): 정확한 항등식과 R 에 무관한 한계. 모든 R (작은 R 포함)."""
from lib import *
mp.dps=70
print('열: a rho b R | (1.3) (1.4) (1.5) (1.7) 잔차 | (1.8) T-(*) 잔차 | |u-u_a| e^R | t | K (>=?) (k/b)H(sig)/(1+vs)^2 | H(sig)')
worst=0
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8'),(3,'.05'),(20,'.95')):
    for b in (2560,10**6,10**12):
        for R in ('.001','.1','1','5','30','300'):
            R=mpf(R);eps=R/b
            if eps>mpf('.1'):continue
            q=Q(a,rho,b,eps);rho_=q.rho;p=q.p
            r3=q.Delta-(q.D1-q.ap)/eps                       # (1.3)
            r4=q.W-(q.t*q.Delta+q.M*(1-q.D1))                # (1.4)
            r5=q.db-b*(1-q.e1)/q.R**2                        # (1.5)
            r7=1/q.n**2-(1-q.ap)**2*q.t**2/(eps**2*q.B)      # (1.6)
            Kq=rho_*q.B*eps**2*q.db/(1-q.ap)**2
            star=log(q.R)/2-log(q.n)+log(q.B/(b*(1-q.ap)))/2-q.t**2*(1-rho_)*q.da/2-Kq/(2*q.n**2)-(1-q.D1)/(2*(1-q.ap))+eps*q.Delta/(2*(1-q.ap))+eps*(1-q.D1)/(2*(1-q.ap)**2*q.t**2)
            r8=q.T-star
            sig=-log(q.pi);H=(1-exp(-sig)-sig*exp(-sig))/(1-exp(-sig))**2
            vs=mpf('1.6')*q.va/rho_*max(eps,mpf(1)/(b-1))
            lowK=mpf(b-1)/b*H/(1+vs)**2
            worst=max(worst,*(abs(x) for x in (r3,r4,r5/b,r7*q.n**2,r8)))
            assert Kq>=lowK and H>=mpf(1)/2 and 0<=q.da<=mpf(a-1)/2 and q.db>=0
            tmin=exp(1)*(1-rho_)/(8*sqrt(2)*a);tmax=sqrt(mpf(2)**(a-3)/(1-rho_));assert tmin<=q.t<=tmax
            print(a,rho,b,N(R,3),'|',N(r3,2),N(r4,2),N(r5,2),N(r7,2),'|',N(r8,2),'|',N(abs(q.u-q.u_a)*exp(R),4),'|',N(q.t,4),'|',N(Kq,6),N(lowK,6),'|',N(H,5))
print('최대 잔차',N(worst,3),'(정밀도 70자리)')
