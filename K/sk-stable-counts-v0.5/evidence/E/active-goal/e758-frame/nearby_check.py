"""Independent Taylor integration, explicit completed joint-density entropy, and free negative channel."""
from flint import arb as I,ctx
from pathlib import Path
import sys
ctx.prec=155
n=256
directory=Path(__file__).parent
c0=I('0.2626823101840736');sc=I('.7');e0=I('.7578');e=I('.758');m=2*e
q=I(sys.argv[1]);delta=I('1e-7');a=I('-.12');tau=I('.99') if sys.argv[1]=='.69' else I('.98')
assert sys.argv[1] in ('.69','.72')
moments=[I(k) for k in ('-.0662724148545','.0555771','-.033772','.00923232','-.000894866')]
def affine_power(c,j):
    from math import comb
    return [comb(j,k)*c**(j-k) for k in range(j+1)]
def fields(l):
    N=27;half=(I('5.25')-I('.005'))/(2*n);start=I('.005')
    out=[]
    for i in range(n):
        center=start+(2*i+1)*half;T=(center-2*e0)/sc
        p=[I(0) for j in range(7)]
        for j,coef in enumerate([l,*moments],start=1):
            for k,b in enumerate(affine_power(T,j)):p[k]+=coef*b*(half/sc)**k
        p[0]-=(center-e0)**2/2;p[1]-=half*(center-e0);p[2]-=half**2/2
        x=[p[0].exp()]
        for j in range(1,N+1):x.append(sum(k*p[k]*x[j-k] for k in range(1,min(6,j)+1))/j)
        sup=(p[0]+sum(abs(p[k])*8**k for k in range(1,7))).exp().upper()
        err=I(0,(sup/(I(8)**(N+1))*(I(8)/7)).upper())
        f=[sum(x[j]/(j+r+1) for j in range(r%2,N+1,2))+err for r in range(3)]
        out.append((2*half*f[0],(center-2*e0)+half*f[1]/f[0],(center-2*e0)**2+2*(center-2*e0)*half*f[1]/f[0]+half**2*f[2]/f[0]))
    return out
def audit():
    lo=c0-I('5e-15');hi=c0+I('5e-15')
    assert sum(w*x for w,x,_ in fields(lo))<0<sum(w*x for w,x,_ in fields(hi))
    z=fields(lo.union(hi));tot=sum(w for w,_,_ in z)
    w=[p/tot for p,_,_ in z]
    v=sum(p*y for p,(_,_,y) in zip(w,z));r=v.sqrt();u=[x/r for _,x,_ in z]
    th=list(map(I,(directory/f'potential-0{sys.argv[1]}-256.txt').read_text().splitlines()));d,g=th[:2];h=th[2:]
    assert len(h)==n and v>I('.544701999998') and v<I('.544702000002')
    sgn=(1,-1);f=[(1+s*q)/2 for s in sgn]
    def ex(i,j):
        b=h[i]+h[j];t=d*(u[i]+u[j])/2+g*u[i]*u[j]
        return [(b+t).exp(),(b-t).exp()]
    row=[[I(0) for i in w] for i in (1,2)]
    for i in range(n):
        for j in range(i+1):
            for k,entry in enumerate(ex(i,j)):
                row[k][i]+=w[j]*entry
                if i!=j:row[k][j]+=w[i]*entry
    normal=[sum(x*y for x,y in zip(w,z)) for z in row]
    ns=[(1-(1-delta)*sum(ff*rr[i]/norm for ff,rr,norm in zip(f,row,normal)))/delta for i in range(n)]
    assert min(x.lower() for x in ns)>I('.995') and max(x.upper() for x in ns)<I('1.005'),(min(x.lower() for x in ns),max(x.upper() for x in ns))
    A=I(0);C=I(0);K=I(0)
    for i in range(n):
        for j in range(i+1):
            p=w[i]*w[j]*(1 if i==j else 2)
            for sign,fs,zs,x in zip(sgn,f,normal,ex(i,j)):
                kr=(1-delta)*x/zs+delta*ns[i]*ns[j]
                z=p*fs*kr
                A+=z*sign*(u[i]+u[j])/2;C+=z*sign*u[i]*u[j]
                K+=z*kr.log()
    # Choose the negative coordinate directly and derive the positive channel using
    # the two original prescribed sums. The two unexplored Gaussian vectors are orthogonal.
    axes=[]
    for s in sgn:
        d0=(1+s*q).sqrt();alpha=s*A/d0;beta=r/d0
        R=1+s*C-alpha**2;M=m+alpha*beta
        dd=alpha**2*M+2*alpha*beta*R
        B=alpha*M+beta*R
        axes.append((R,dd,B,alpha*beta))
    (rp,dp,bp,tp),(rm,dm,bm,tm)=axes
    lm,vm=(I('-.05254'),I('1')) if sys.argv[1]=='.69' else (I('-.04265'),I('.99736'))
    lp=(2*a-dp-dm-rm*lm)/rp
    vp=(2*(v+a*a+tau)-bp*bp-bm*bm-rp*(tp+lp)**2-rm*(tm+lm)**2-rm*vm)/rp
    assert rp>0 and rm>0 and vp>0
    V=I(1)-q*q
    b0=-(f[0]*f[0].log()+f[1]*f[1].log())-I(2).log()-V.log()/2+v*q*(C-q)/V+m*r*q*A/V+v*(1+q*q)*A*A/(2*V*V)
    norm=lambda t:(t-1-t.log())/2
    gain=a*a/2+2*norm(tau)-(lm*lm+lp*lp)/4-norm(vp)-norm(vm)
    excess=b0+gain-K
    assert excess>(I('.000035') if sys.argv[1]=='.69' else I('.000149')),excess
    print('point',q,'v',v,'A',A,'C',C,'KL',K,'channel',gain,'primal excess',excess,flush=True)
    # The comparison uses this same complete, feasible witness at both thresholds.
    def witnesses(request):return excess>request
    cap=I('.00005') if sys.argv[1]=='.69' else I('.00016')
    assert excess<cap and not witnesses(cap)
    print('altered threshold rejected',cap)
if __name__=='__main__':audit()
