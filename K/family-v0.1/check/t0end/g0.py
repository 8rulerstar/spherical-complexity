"""극한 부등식의 T = 0 판: R = R0(n,w) 에서 G(c) = B(c) + mu_b((1-c) R0; n) 의 sup 을 c 구간별로.
(1) c >= .5 (층 포함), (2) .1 <= |c| < .5, (3) 인공물 영역의 크기: G > 0 인 |c| 의 최댓값 c_art 과 어림값 sqrt(2 N^2 e^{-R0}/(1-w)).
(4) 보조정리 E2' 의 상계 확인: G <= 1/2 log(1+2r) - om(n) (모든 c), G <= -(1-w)c^2/2 - 1/2 log(1-e^{-2r}) + N^2 e^{-r}."""
import numpy as np
def mu(r,n):
    e=np.exp(-r);return -.5*np.log(-np.expm1(-2*r))+(n+1/n)**2*e*(-np.expm1(-r))/(-np.expm1(-2*r)+2*r*e)
def om(n):return 1/(4*n*n)+np.log(n)-n*n/4
u=np.logspace(-12,0,6000)[:-1]          # 1-c
cpos=1-u;call=np.concatenate([cpos,-cpos[cpos>0],np.linspace(-.999,.999,4001)]);call=call[np.abs(call)>1e-9]
print('w     n     R0        sup(c>=.5)  위치 r     sup(.1<=|c|<.5)  c_art   어림     위반(L) 위반(Bk)  -om(n)')
for w in(.71,.5864,.5154,.4084,.2874,.2203,.05):
    for n in(.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99):
        R0=n*n*np.exp(1+w/2+1/n**2)
        if R0>1e280:continue
        c=call;r=(1-c)*R0;B=.5*np.log1p(-c*c)+w/2*c*c/(1+c*c)
        with np.errstate(all='ignore'):G=B+mu(r,n)
        G=np.where(np.isfinite(G),G,B)
        m1=c>=.5;i=np.argmax(G[m1]);m2=(np.abs(c)>=.1)&(np.abs(c)<.5);pos=np.abs(c)[G>0]
        L=.5*np.log1p(2*r)-om(n)
        with np.errstate(all='ignore'):Bk=-(1-w)*c*c/2-.5*np.log(-np.expm1(-2*r))+(n+1/n)**2*np.exp(-r)
        Bk=np.where(np.isfinite(Bk),Bk,-(1-w)*c*c/2)
        print('%.4f %.2f %9.3g  %+.5f  %8.3g  %+.5f  %.4f  %.4f  %+.1e %+.1e  %+.5f'%(w,n,R0,G[m1][i],r[m1][i],G[m2].max(),pos.max() if len(pos) else 0,np.sqrt(2*(n+1/n)**2*np.exp(-R0)/(1-w)),(G-L).max(),(G-Bk).max(),-om(n)))
