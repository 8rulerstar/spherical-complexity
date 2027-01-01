"""(2.1)-(2.10): 보조정리 A' 의 전개. 각 양의 (값 - 극한) 을 주장한 오차 꼴로 나눈 비가 n -> 0, b -> 무한대 에서 유계인지.
점: n = 목표값 (가까운 가지) 과 T = 0 (n = n*(b))."""
from lib import *
mp.dps=50
print('열: a rho b 점 | n R eps | (u) (t) (b0) (h) (v) (la) (M) (beta eps) (n^2) (W) | rT/(eps+1/R^2) | (T-Tlim)R, 1+w | R/R0')
mx={}
def rec(k,x):
    mx[k]=max(mx.get(k,0),abs(x));return N(x,3)
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8')):
    for b in (10**4,10**6,10**9,10**14,10**20,10**30):
        pts=[('T0',eps_at(a,rho,b,'T',0))]+[('n'+s,eps_at(a,rho,b,'n',s)) for s in ('.2','.5','.9','1')]
        for name,eps in pts:
            if eps is None:continue
            q=Q(a,rho,b,eps);r=q.rho;R=q.R;eR=exp(-R);E1=eps+eR;E2=eps+b*eR
            out=[(rec('u',(q.u-q.u_a)/eR) if R<60 else '-'),rec('t',(q.t-q.t0)/E1),rec('b0',(q.b0-q.b00)/E1),rec('h',(q.h-q.h0)/E1),
                 rec('v',(q.v-q.va)/E2),rec('la',(q.la-q.la0)/E2),rec('M',(q.M-1/(r*q.t0))/E1),rec('be',(q.be*eps-q.t0)/E1),
                 rec('n2',(q.n**2*r*q.t0**2/(R*eps)-1)/(E1+mpf(1)/b)),
                 rec('W',(q.W-r*q.t0/(R*eps)-q.va*q.t0/2-1/q.t0)/(eps+1/R+b*eR/R))]
            rT=q.T-q.Tlim()-(1+q.w)/R
            print(a,rho,'1e%d'%round(float(mp.log10(b))),name,'|',N(q.n,4),N(R,4),N(eps,3),'|',*out,'|',rec('rT',rT/(eps+1/R**2+R*eR/q.n**2)),'|',N((q.T-q.Tlim())*R,4),N(1+q.w,4),'|',N(R/q.R0(),6),flush=True)
print('비의 최댓값:',{k:N(v,3) for k,v in mx.items()})
