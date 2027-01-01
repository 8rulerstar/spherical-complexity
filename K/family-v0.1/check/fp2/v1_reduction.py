"""1절 검증: 대칭 축소.
(a) 8x8 조건부 공분산의 대칭 (S11 = S22, S12 = S12^T, 두 점의 자료 벡터가 같음) 과 Q8 = 2 v' Sig+^{-1} v ((1.6)).
(b) 축소 모형: 정의 (lemAR/rlib.py 의 Kred, (R.2)) = 정의에서 만든 대칭 블록 = red3 닫힌 꼴 ((1.9) 의 red 판).
(c) 정확한 모형: common.L2 (32-energy-exponent/check/identities.py 의 K, 12x12) = (1.9) 의 ex 판 (정의에서 만든 블록) = 닫힌 섭동 꼴 (4.6)-(4.9).
출력: 각 차의 절댓값 (정밀도 한계 수준이어야 한다)."""
from p2lib import *
import rlib
def Lred_def(D,c):
    a,b,rho,p,eps=D['a'],D['b'],D['rho'],D['p'],D['eps'];q=p+eps*c;h,E,y=D['h'],D['E'],D['y'];lE=a*h/p
    K3=rlib.Kred(a,rho,b,triple(q,p),[False,True,True],[h,E,E],[lE,y,y])
    K2=rlib.Kred(a,rho,b,[[mpf(1),mpf(0)],[p,sqrt(p-p*p)]],[True,False],[E,h],[y,lE])
    K1=rlib.Kred(a,rho,b,[[sqrt(p)]],[False],[h],[lE])
    return K3-2*K2+K1
for (a,rho,x,b) in [(4,'.6','.45',2560),(3,'.3','.35',10240),(8,'.8','.4',2560),(5,'.2','.12',40960),(3,'.5','.2',163840)]:
    D=setup(a,rho,x,b);R=D['R'];worst=dict(a=mpf(0),b1=mpf(0),b2=mpf(0),c1=mpf(0),c2=mpf(0),sym=mpf(0),q8=mpf(0))
    for c in ['-.999999','-.9','-.3','0','.2','.7','.99']+[1-mpf(s)/R for s in('3','.3','1e-4','1e-9')]:
        c=mpf(c);q=D['p']+D['eps']*c
        for model in('red','ex'):
            S,v,Qz,res,Q8=brute(D,c,model);S0,v0,Qz0,_,Q0=brute(D,c,model,onept=True)
            Qt=(v.T*lu_solve(S,v))[0];worst['sym']=max(worst['sym'],res);worst['q8']=max(worst['q8'],abs(Q8-2*Qt)/(1+abs(Q8)));worst['a']=max(worst['a'],abs(Qz-Qz0))
            Lb=vol(D,c,model)+Q0-Qt   # 정의에서 만든 블록으로 계산한 (1.9)
            Lc=L2closed(D,c,model)    # 닫힌 꼴
            if model=='red':
                worst['b1']=max(worst['b1'],abs(Lb-Lred_def(D,c)));worst['b2']=max(worst['b2'],abs(Lb-Lc))
            else:
                worst['c1']=max(worst['c1'],abs(Lb-L2(D,q)));worst['c2']=max(worst['c2'],abs(Lb-Lc))
    print('a %d rho %s x %s b %d dps %d n %s | 대칭 잔차 %s, Q8-2Qt %s, Qz(삼중점)-Qz(한 점) %s | red: 블록-정의(R.2) %s, 블록-red3 %s | ex: 블록-K(12x12) %s, 블록-닫힌 섭동 꼴 %s'%(
        a,rho,x,b,mp.dps,nstr(D['n'],4),*[nstr(worst[k],3) for k in('sym','q8','a','b1','b2','c1','c2')]),flush=True)
