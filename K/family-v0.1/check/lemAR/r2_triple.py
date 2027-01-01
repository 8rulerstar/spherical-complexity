"""R(i) 삼중점 L2 와 쌍 L1.
(1) 축소 모형의 지수 (rlib.Kred 로 정의대로) = e1check/red3.py 의 닫힌 꼴 L2red,
(2) 정확한 L2 (참 자료, zeta = p la - a h != 0) 와의 차이의 크기,
(3) |P_ex - P_red| <= C b^3 p^b, lam_min(P_red) >= min(lam_a, 4 rho)(1-|q|^b)/(56 b)  (R.10), lam_a >= al sig_min^(2a+2)/(8a^2+4)  (보조정리 N),
(4) L1: 정확한 값과 순수 a 모형의 차이.
인자: a rho x"""
import sys
from rlib import *
from red3 import L2red
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3]
def gram_sig(pts):
    n=len(pts);G=matrix(n)
    for i in range(n):
        for j in range(n):G[i,j]=dot(pts[i],pts[j])
    return sqrt(lmin(G))
for b in(640,2560,10240,40960):
    D=setup(a,rho,x,b,extra=70);p,eps,E,y,h,la,T,X,R=D['p'],D['eps'],D['E'],D['y'],D['h'],D['la'],D['T'],D['X'],D['R'];rh=D['rho'];pb=p**b;al=(1-rh)/a
    lE=a*h/p;sp=sqrt(p)
    one_ex=D['one'];one_red=Kred(a,rho,b,[[sp]],[False],[h],[lE])
    Tr=Tred(a,rho,b,p,E,y,p,h,mpf(0))
    print('# a',a,'rho',rho,'x',x,'b',b,'p^b',nstr(pb,3),'zeta/(b p^b)',nstr((la*p-a*h)/(b*pb),4),'| c_ex',nstr(one_ex,2),'c_red/(b p^b)',nstr(one_red/(b*pb),4),'(T-T_red)/(b p^b)',nstr((T-Tr)/(b*pb),4))
    for lab,c in [('c',mpf(s)) for s in('-.99','-.5','0','.5','.9')]+[('r',1-mpf(s)/R) for s in('10','1','.1','.001')]:
        q=p+eps*c;pts=triple(q,p);un=[False,True,True]
        ex=L2(D,q);Pm=Pred(a,rho,b,pts,un);k3=Kred(a,rho,b,pts,un,[h,E,E],[lE,y,y],Pm=Pm);rm=k3-2*Tr+one_red;cf=L2red(D,q)
        Pe,_,_=Pex(a,rho,b,pts,un);Pr=Pm[0]
        Pa,_,_=Pred(a,rho,b,pts,[False,False,False]);la_=lmin(Pa);sg=gram_sig(pts);lm=lmin(Pr)
        print('  %s %s r %s L2_ex %s | 닫힌식-축소모형 %s | (ex-red)/(b p^b) %s /(b^2 p^b) %s | |Pex-Pred|/(b^3 p^b) %s | lam_min(Pred) %s /하한(R.10) %s | lam_a/하한(N) %s'%(lab,nstr(c,6),nstr((1-c)*R,4),nstr(ex,8),nstr(cf-rm,2),nstr((ex-rm)/(b*pb),4),nstr((ex-rm)/(b*b*pb),3),nstr(opnorm(Pe-Pr)/(b**3*pb),3),nstr(lm,3),nstr(lm/(min(la_,4*rh)*(1-abs(q)**b)/(56*b)),3),nstr(la_/(al*sg**(2*a+2)/(8*a*a+4)),3)),flush=True)
    # L1
    for qq in('-.99','-.9','-.5','0','.3','.6','.9','.99','.9999'):
        if a%2==1 and b%2==1:continue
        q=mpf(qq)*p;pts=[[sp,mpf(0)],[q/sp,sqrt(p-q*q/p)]]
        ex=K(X,pts,[h,h],[la,la])-2*one_ex;Pm=Pred(a,rho,b,pts,[False,False]);rm=Kred(a,rho,b,pts,[False,False],[h,h],[lE,lE],Pm=Pm)-2*one_red
        Pe,_,_=Pex(a,rho,b,pts,[False,False]);dP=Pe-Pm[0];sg=gram_sig(pts);lm=lmin(Pm[0])
        print('  L1 q/p %s L1_ex %s (ex-red)/(b p^b) %s /(b^2 p^b) %s | P_ex-P_a: 최소 고윳값/p^b %s 노름/(2 rho p^(b-1)) %s | lam_a/하한(N) %s'%(qq,nstr(ex,8),nstr((ex-rm)/(b*pb),4),nstr((ex-rm)/(b*b*pb),3),nstr(lmin(dP)/pb,2),nstr(opnorm(dP)/(2*rh*p**(b-1)),3),nstr(lm/(al*sg**(2*a+2)/(8*a*a+4)),3)),flush=True)
