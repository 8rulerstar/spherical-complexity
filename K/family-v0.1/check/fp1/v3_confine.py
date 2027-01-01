"""2절 (가둠). eps 로그 격자 전체 (R = 1e-3 부터 eps = eps_0 까지) 에서
(2.2) T <= Ubar := (1/2) log(1+sig) + (1/2) log s - (kap0/2) H(sig) s + va/(2 rho k)   (n <= 1 인 모든 점),
(2.3) s >= c1 k/(1+sig)^2,
그리고 T >= 0, n <= 1 인 점에서 결론 (2.5)-(2.9): s <= (10/3) log(1+sig) + 4.68, s <= 2 log R, R >= R0 (1 - C/R), R sqrt(log b / b), eps sqrt(b), b^3 p^b."""
from lib import *
mp.dps=40
eps0=mpf('.02')
print('열: a rho b | n<=1 인 격자점 수, (2.2) 위반, (2.3) 위반 | T>=0,n<=1 인 점 수 | 그 점들에서: min (2logR - s), max s/((10/3)log(1+sig)+4.68), min R sqrt(log b/b), max R/sqrt b, min R/R0, max (R0-R), max log10(b^3 p^b) | 끝점 T=0: n*, s*-(logb+loglogb)/2, R* sqrt(log b/(2 rho t0^2 b))')
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8'),(3,'.05'),(20,'.95')):
    for b in (2560,10**5,10**8,10**12,10**20):
        lo=log(mpf('1e-3')/b,10);hi=log(eps0,10);es=[mpf(10)**(lo+(hi-lo)*j/500) for j in range(501)]
        cnt=bad2=bad3=0;pos=[]
        for e in es:
            q=Q(a,rho,b,e)
            if q.n>1:continue
            cnt+=1;k=b-1;r=q.rho;sig=-log(q.pi);H=(1-exp(-sig)-sig*exp(-sig))/(1-exp(-sig))**2;s=1/q.n**2
            tmin=exp(1)*(1-r)/(8*sqrt(2)*a);vth=1/(tmin*sqrt(r*k));vs=mpf('1.6')*q.va/r*max(e,mpf(1)/k)
            kap0=(1-vth)*mpf(k)/b/(1+vs)**2
            Ub=log(1+sig)/2+log(s)/2-kap0/2*H*s+q.va/(2*r*k)
            if vth<1 and q.T>Ub:bad2+=1
            c1=r*tmin**2/(1+q.va/(r*k))
            if s<c1*k/(1+sig)**2:bad3+=1
            if q.T>=0:pos.append((q,sig,s))
        ee=eps_at(a,rho,b,'T',0);qe=Q(a,rho,b,ee) if ee else None
        end=(N(qe.n,4),N(1/qe.n**2-(log(mpf(b))+log(log(mpf(b))))/2,4),N(qe.R*sqrt(log(mpf(b))/(2*qe.rho*qe.t0**2*b)),4)) if qe and qe.n<1 else '없음'
        if pos:
            lb=log(mpf(b))
            st=(N(min(2*log(q.R)-s for q,sig,s in pos),4),N(max(s/(mpf(10)/3*log(1+sig)+mpf('4.68')) for q,sig,s in pos),3),
                N(min(q.R*sqrt(lb/b) for q,sig,s in pos),4),N(max(q.R/sqrt(mpf(b)) for q,sig,s in pos),4),N(min(q.R/q.R0() for q,sig,s in pos),5),N(max(q.R0()-q.R for q,sig,s in pos),4),
                N(max((3*lb+b*log(q.p))/log(10) for q,sig,s in pos),4))
        else:st='(없음)'
        print(a,rho,'1e%.1f'%float(mp.log10(b)),'|',cnt,bad2,bad3,'|',len(pos),'|',st,'|',end,flush=True)
