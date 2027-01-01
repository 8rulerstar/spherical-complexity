"""v4: 보조정리 K (라그랑주 상계 W, 정확한 모형) 를 새 범위에서. 식 (6.1)-(6.9).
(a) W(0) = 0, 최대점 = 기준 자료, W'(0) = 0 (정확한 항등식).
(b) W'' - psi'' 와 W - psi 의 크기 (x R 과 / eps), W - W_red 와 그 2계 차분 (지수적으로 작음).
(c) [-kappa_a, 1/5] 에서 W <= 0, [-kappa_0, 1/5] 에서 W'' <= -(1-w)/2."""
from lib3 import *
import sys
cases=[(3,'.5'),(5,'.1'),(8,'.8')] if len(sys.argv)<2 else [(int(sys.argv[1]),sys.argv[2])]
for a,rho in cases:
    L=lim0(a,rho);w=L['w'];ks=(1-w)/(2*w);ka=min(mpf(1)/4,ks);k0=(sqrt(2/(1+w))-1)/2
    print('a',a,'rho',rho,'w',mp.nstr(w,6),'kappa_a',mp.nstr(ka,4),'kappa_0',mp.nstr(k0,4),"psi''(0)",mp.nstr(-2+2*w,6))
    for b,tgt,what in((2560,0,'T'),(40960,0,'T'),(40960,.95,'n'),(655360,0,'T')):
        D=setup(a,rho,b,tgt,what,extra=70);eps,R=D['eps'],D['R'];W,ref=Wmaker(D);Wr,_=Wmaker(D,True)
        v0,zs,H=W(mpf(0),True);dd=mpf(10)**-10
        d2=lambda f,k:(f(k+dd)-2*f(k)+f(k-dd))/dd**2
        print(' b',b,'n',mp.nstr(D['n'],4),'T',mp.nstr(D['T'],3),'R',mp.nstr(R,4),'eps',mp.nstr(eps,3),'| W(0)',mp.nstr(v0,2),'최대점-기준(상대)',mp.nstr(max(abs(zs[i]-ref[i])/abs(ref[i]) for i in range(3)),2),
              "W'(0)",mp.nstr((W(dd)-W(-dd))/(2*dd),2),"| W''(0)-psi''(0):",mp.nstr(d2(W,mpf(0))+2-2*w,4),'(/eps',mp.nstr((d2(W,mpf(0))+2-2*w)/eps,4),', xR',mp.nstr((d2(W,mpf(0))+2-2*w)*R,4),')',flush=True)
        grid=[-ka+(mpf(1)/5+ka)*i/16 for i in range(17)];mxW=-9;mxd=0;mxdd=0;mxpsi=0;mxpp=0;mxW2=-9
        for kap in grid:
            if abs(kap)<mpf(10)**-6:continue
            val=W(kap);vr=Wr(kap);mxW=max(mxW,val/kap**2);mxd=max(mxd,abs(val-vr));mxpsi=max(mxpsi,abs(val-psi(w,kap)))
            s2=d2(W,kap);mxdd=max(mxdd,abs(s2-d2(Wr,kap)));mxpp=max(mxpp,abs(s2-(-2/(1-2*kap)**2+2*w)))
            if kap>=-k0:mxW2=max(mxW2,s2)
        print('    격자 16점: max W/kap^2 =',mp.nstr(mxW,4),'| max|W-psi| =',mp.nstr(mxpsi,3),'(xR',mp.nstr(mxpsi*R,3),", /eps",mp.nstr(mxpsi/eps,3),") | max|W''-psi''| =",mp.nstr(mxpp,3),'(xR',mp.nstr(mxpp*R,3),'/eps',mp.nstr(mxpp/eps,3),") | [-kappa_0, 1/5] 에서 max W'' =",mp.nstr(mxW2,4),'(-(1-w)/2 =',mp.nstr(-(1-w)/2,4),') | max|W-W_red| =',mp.nstr(mxd,2),"max|W''-W_red''| =",mp.nstr(mxdd,2),'(e^{-R/5} =',mp.nstr(exp(-R/5),2),')',flush=True)
