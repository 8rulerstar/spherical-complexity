"""2절 검증: 새 축척 Dg = diag(eps, b^(-1/2), sqrt(N_t), 1) 에서 E1 의 각 양이 n (즉 x) 에 고른가.
인자: a rho. 점: b = 40960, 655360, 10485760 에서 T = 0 (가까운 가지), n = .5 (T >= 0 일 때만), .8, .95.
열: R, n, eps, R(T - T_lim) [(3.4)], R((F-h)/eps - t v_a/2) [(2.14)], R(g sqrt(b/rho) - N)/N... [(2.15)],
 c 격자 위 최대: 1/lam_min(S0) [(2.11)], ||E||/sqrt(eps) [(2.12)], |v~_t|,|v~_n| /sqrt(eps) [(2.13)],
 R|Qt - 주요항| [(2.16)], |Q0 - 주요항|/eps [(2.17)], |부피 항 차|/eps [(2.18)], R|L2red - G| [(2.1)], 그 위치 r."""
import sys,time
from p2lib import *
from tc import near_eps
from mpmath import eigsy
a=int(sys.argv[1]);rho=sys.argv[2];BS=[int(s) for s in sys.argv[3].split(',')] if len(sys.argv)>3 else [40960,655360,10485760]
t0=time.time()
for b in BS:
    X=mix(a,rho,b)
    for tag in('T0','n.5','n.8','n.95'):
        mp.dps=40;eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:])
        if eps is None:print(a,rho,b,tag,'점 없음');continue
        D=setup_eps(a,rho,b,eps);R,n,w,t,T=D['R'],D['n'],D['w'],D['t'],D['T']
        if T<-mpf(10)**-20:print(a,rho,b,tag,'T<0, 건너뜀 (n %s)'%nstr(n,4));continue
        rh=D['rho'];va=(1-rh)*(a-1);N=n+1/n;F=(b*D['E']-D['y'])/(b-a);g=(D['y']-a*D['E'])/(b-a);h=D['h'];p=D['p']
        e1=R*(T-Tlim(n,R,w));e2=R*((F-h)/eps-t*va/2);e3=R*(g*g*b/rh-N*N)
        mx=dict(il=mpf(0),E=mpf(0),vt=mpf(0),vn=mpf(0),Qt=mpf(0),Q0=mpf(0),vol=mpf(0),tot=(mpf(0),0))
        cs=[mpf(s) for s in('-.999999','-.9','-.5','-.25','.25','.5','.9')]+[1-mpf(s)/R for s in('100','30','10','3','1','.3','.01','1e-5')]
        for c in cs:
            if not -1<c<1:continue
            q=p+eps*c;r=(1-c)*R;vl,Q0,Qt,S,v,S0,v0=L2red(D,q,parts=True);St,vt,dg=scale4(D,c,S,v);Sr=S0ref(D,c,S);E=St-Sr
            lam=min(eigsy(Sr,eigvals_only=True));mx['il']=max(mx['il'],1/lam);mx['E']=max(mx['E'],opn(E)/sqrt(eps))
            mx['vt']=max(mx['vt'],abs(vt[2])/sqrt(eps));mx['vn']=max(mx['vn'],abs(vt[3])/sqrt(eps))
            main=(F-h)**2/S[0,0]+g*g*b/rh*Nt(r)/Db(r);mx['Qt']=max(mx['Qt'],R*abs(Qt-main))
            K1=S0[0,0];mx['Q0']=max(mx['Q0'],abs(Q0-g*g*b/rh-(F-h)**2/K1)/eps)
            mx['vol']=max(mx['vol'],abs(vl-log(1-c*c)/2+log(1-exp(-2*r))/2)/eps)
            df=R*abs(vl+Q0-Qt-Gfun(c,w,R,n));mx['tot']=max(mx['tot'],(df,r))
        print('a %d rho %s b %d %s | R %s n %s eps %s x %s | R(T-Tlim) %s R(v0~-t v_a/2) %s R(g^2 b/rho-N^2) %s | 1/lam %s ||E||/sqrt(eps) %s vt,vn/sqrt(eps) %s %s | R|Qt-main| %s |Q0-main|/eps %s |vol|/eps %s | R|L2red-G| %s (r %s) | %.0fs'%(
            a,rho,b,tag,nstr(R,5),nstr(n,4),nstr(eps,3),nstr(D['x'],3),nstr(e1,4),nstr(e2,4),nstr(e3,4),nstr(mx['il'],3),nstr(mx['E'],3),nstr(mx['vt'],3),nstr(mx['vn'],3),
            nstr(mx['Qt'],3),nstr(mx['Q0'],3),nstr(mx['vol'],3),nstr(mx['tot'][0],4),nstr(mx['tot'][1],3),time.time()-t0),flush=True)
