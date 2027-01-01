"""4절 검증: 정확한 모형과 축소 모형의 차가 c in (-1,1) 전체 (양 끝 포함) 에서 고르게 C b (1+N^2) p^b 이하.
점마다 c 격자 (c = -1+1e-12 ... r = 1e-12) 위 최대:
 ||Dg^-1 Delta+ Dg^-1||/(b p^b) [(4.10)], |Dg^-1 dv|/(b p^b) [(4.11)], 한 점의 같은 양 [(4.12)], |부피 항 차|/p^b [(4.13)],
 |L2 - L2red|/(b (1+N^2) p^b) [(4.1)], zeta 의 닫힌 꼴 (0.4) 의 상대 잔차, 그리고 참고로 축척 전 lam_min(Sig+) 의 최소 (끝에서 0 으로 간다는 것을 보이려고)."""
import sys,time
from p2lib import *
from tc import near_eps
from mpmath import eigsy
PTS=[(3,'.5',40960,'T0'),(3,'.5',655360,'T0'),(3,'.5',655360,'n.95'),(4,'.6',40960,'T0'),(5,'.2',655360,'T0'),(8,'.8',40960,'n.8'),(3,'.3',10240,'n.9'),(4,'.6',10485760,'T0')]
t0=time.time()
for a,rho,b,tag in PTS:
    X=mix(a,rho,b);mp.dps=40;eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:]);D=setup_eps(a,rho,b,eps,extra=110);R,n,p=D['R'],D['n'],D['p'];N=n+1/n;pb=p**b
    mx=dict(Dp=mpf(0),dv=mpf(0),D0=mpf(0),dv0=mpf(0),vol=mpf(0),tot=(mpf(0),0));lmin=mpf(10)**9
    cs=[-1+mpf(s) for s in('1e-12','1e-6','.01','.3')]+[mpf(s) for s in('-.25','0','.25','.6')]+[1-mpf(s)/R for s in('100','20','5','1','.1','1e-3','1e-6','1e-12')]
    for c in cs:
        if not -1<c<1:continue
        d=delta_formulas(D,c);q=p+eps*c;_,Q0,Qt,S,v,S0,v0=L2red(D,q,parts=True)
        St,vt,dg=scale4(D,c,d['Dp'],d['dv']);mx['Dp']=max(mx['Dp'],opn(St)/(b*pb));mx['dv']=max(mx['dv'],norm(vt)/(b*pb))
        dg0=[eps,1/sqrt(mpf(b)),mpf(1)];M=matrix(3)
        for i in range(3):
            for j in range(3):M[i,j]=d['D0'][i,j]/(dg0[i]*dg0[j])
        mx['D0']=max(mx['D0'],opn(M)/(b*pb));mx['dv0']=max(mx['dv0'],sqrt(sum((d['dv0'][i]/dg0[i])**2 for i in range(3)))/(b*pb))
        mx['vol']=max(mx['vol'],abs(vol(D,c,'ex')-vol(D,c,'red'))/pb)
        df=abs(L2closed(D,c,'ex')-L2closed(D,c,'red'))/(b*(1+N*N)*pb);mx['tot']=max(mx['tot'],(df,c))
        lmin=min(lmin,min(eigsy(S,eigvals_only=True)))
    zr=abs(delta_formulas(D,mpf(0))['zeta']/(D['rho']*(b-a)*p**(b-1)*(D['t']+p*D['b0']/b))-1)
    print('a %d rho %s b %d %s R %s n %s p^b %s | (0.4) 잔차 %s | ||Delta+~||/(b p^b) %s |dv~|/(b p^b) %s | 한 점 %s %s | 부피/p^b %s | |L2-L2red|/(b(1+N^2)p^b) %s (c %s) | min lam_min(Sig+) (축척 전) %s | %.0fs'%(
        a,rho,b,tag,nstr(R,5),nstr(n,4),nstr(pb,3),nstr(zr,2),nstr(mx['Dp'],3),nstr(mx['dv'],3),nstr(mx['D0'],3),nstr(mx['dv0'],3),nstr(mx['vol'],3),nstr(mx['tot'][0],3),nstr(mx['tot'][1],6),nstr(lmin,3),time.time()-t0),flush=True)
