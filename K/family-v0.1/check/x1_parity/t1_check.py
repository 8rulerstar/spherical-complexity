"""t1: 닫힌 꼴 L1 (x1lib.L1) 대 정의 (identities.K). 그리고 c(h,la)=0, 띠 최대값을 lemDC/s8c_out.txt 와 대조."""
from x1lib import *
import time;t0=time.time()
for a,rho,xx,b in [(4,'.6','.45',641),(4,'.6','.45',2561),(6,'.5','.3',2561),(8,'.8','.4',2561),(4,'.3','.25',641)]:
    D=setup(a,rho,b,mpf(xx)/sqrt(mpf(b)),extra=120);w=mpf(0)
    for sg in ['.99','.75','.3','.01','1e-4']+[D['pba']*mpf(s) for s in ('30','3','1','.3','.01')]:
        A=L1(D,sg);Bv=L1def(D,sg);w=max(w,abs(A-Bv)/(1+abs(A)))
    ts=4*D['rho']*D['t']**2*D['p']**(a-2)/(1-D['V']*D['t']**2)
    tt,v=golden(lambda lt:L1(D,exp(lt)*D['pba']),log(ts/5),log(ts*5));Kp,gm=Gmax(D)
    print('a',a,'rho',rho,'x',xx,'b',b,'n',mp.nstr(D['n'],4),'T',mp.nstr(D['T'],4),'| 닫힌꼴-정의 최대 상대차',mp.nstr(w,3),
      '| 띠 최대 L1 =',mp.nstr(v,6),'tt =',mp.nstr(exp(tt),7),'| L1 b^2 =',mp.nstr(v*b*b,6),'| sup G =',mp.nstr(gm,6),'| -(1-Vt^2)em^2/4 =',mp.nstr(-(1-D['V']*D['t']**2)*D['em']**2/4,6))
print('sec',round(time.time()-t0,1))
