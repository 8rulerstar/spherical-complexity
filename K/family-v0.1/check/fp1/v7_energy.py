"""(3.5) dh/deps = -(a/2) h0 + O(eps + b e^-R), (1.11') h - h0 p^(a/2) = O(e^-R), (3.8) 에너지 구간의 길이 E(eps_*) - E(eps_delta) 대 rho t0 (1/R_* - 1/R_delta) 와 sqrt(rho log b/(2b))."""
from lib import *
mp.dps=50
print('열: a rho b | eps_* eps_delta (delta=.05) | n_* | T(eps_delta) | E_*-E_delta , rho t0(1/R_*-1/R_d) , sqrt(rho log b/(2b)) | h_eps/(-(a/2)h0) 의 (값-1)/(eps+b e^-R) 두 끝 | (h-h0 p^(a/2)) e^R (R<60 일 때)')
for a,rho in ((3,'.5'),(4,'.6'),(5,'.2'),(8,'.8')):
    for b in (10**4,10**6,10**9,10**14,10**20):
        e1=eps_at(a,rho,b,'T',0);e2=eps_at(a,rho,b,'n','.95');q1=Q(a,rho,b,e1);q2=Q(a,rho,b,e2);r=q1.rho
        hs=[]
        for q in (q1,q2):
            dh=mp.diff(lambda e:Q(a,rho,b,e).h,q.eps);hs.append(N((dh/(-mpf(a)/2*q.h0)-1)/(q.eps+b*exp(-q.R)),3))
        hh=N((q1.h-q1.h0*q1.p**(mpf(a)/2))*exp(q1.R),3) if q1.R<60 else '-'
        print(a,rho,'1e%d'%round(float(mp.log10(b))),'|',N(e1,4),N(e2,4),'|',N(q1.n,4),'|',N(q2.T,4),'|',N(q1.E-q2.E,5),N(r*q1.t0*(1/q1.R-1/q2.R),5),N(sqrt(r*log(mpf(b))/(2*b)),5),'|',*hs,'|',hh,flush=True)
