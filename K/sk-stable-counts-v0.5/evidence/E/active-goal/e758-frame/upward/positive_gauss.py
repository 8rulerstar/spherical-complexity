"""A feasible piecewise-constant copula on the exact one-state field measure."""
from pathlib import Path
import sys
from math import comb
from flint import arb as R,acb as Z,ctx
P=Path(__file__).parent
sys.path.insert(0,str(P.parent/'shape-proof'))
import single
n=int(sys.argv[1]) if len(sys.argv)>1 else 512
order=int(sys.argv[2]) if len(sys.argv)>2 else 12
ctx.prec=152
q=R('.9425');e=R(sys.argv[3]);m=2*e;a=R('-.098');tau=R('.95853305785124')
f=[(1+q)/2,(1-q)/2]
eps=R('1e-7')
v=R('.550049999997').union(R('.550050000003'));r=v.sqrt()
coefs=(P/f'fine-potential-{n}.txt').read_text().splitlines()
assert len(coefs)==n+2
wx,wy,*h=map(R,coefs)
c=R(single.cfg['lcenter'])
for rad in ['5e-14','1e-13','5e-13','1e-12']:
    lo=c-R(rad);hi=c+R(rad)
    if single.moments(lo,25,43)[1]<0<single.moments(hi,25,43)[1]:break
else:raise ArithmeticError('mean root not bracketed')
l=lo.union(hi)
def law():
    b,L,m=single.b,single.L,single.m
    w=(L-b)/n;us=[];weights=[]
    for j in range(n):
        c=b+(R(j)+R('.5'))*w
        surround=Z(c+R(0,(3*w/2).upper()),R(0,w.upper()))
        sup=single.power(surround,l).real.exp().upper()
        error=w*sup/((2*order+1)*comb(2*order,order)**2)
        mass=R(0,error.upper())
        xu=R(0,(error*(1+abs((surround-m)/r))).upper())
        for x,t in single.quad(order):
            u=c+x*w/2
            ww=t*w/2*single.power(u,l).exp()
            mass+=ww
            xu+=ww*((u-m)/r)
        us.append(xu/mass);weights.append(mass)
    tot=sum(weights);return [x/tot for x in weights],us
def KL(z):return (z-1-z.log())/2
def conditional(q,x,y):
    eta=R('-.00964');L0=[];R_=[];D_=[];d=[];B2=[]
    for s in (1,-1):
        den=1+s*q
        R_.append(1+s*y-x*x/den)
        D_.append(s*r*x/den)
        d.append(x*x*(m+D_[-1])/den+2*D_[-1]*R_[-1])
        B2.append((s*m*x+r*(1+s*y))**2/den)
    assert all(z>0 for z in R_)
    W=[1-4*eta*z for z in R_]
    lam=(2*a-sum(d)-sum(4*eta*dj*rr**2/w for dj,rr,w in zip(D_,R_,W)))/sum(2*rr**2/w for rr,w in zip(R_,W))
    L0=[2*rr*(lam+2*eta*dj)/w for rr,dj,w in zip(R_,D_,W)]
    V0=[1/(1-2*eta*rr) for rr in R_]
    rem=2*(v+a*a+tau)-sum(B2)-sum(rr*(ll+dj)**2 for rr,ll,dj in zip(R_,L0,D_))
    scale=rem/sum(rr*vv for rr,vv in zip(R_,V0))
    assert scale>0
    cost=sum(ll**2/4+KL(vv*scale) for ll,vv in zip(L0,V0))
    return a*a/2+2*KL(tau)-cost
def test():
    w,U=law()
    assert abs(sum(w)-1)<R('1e-12')
    avg=[1*x/sum(w) for x in w]
    hsum=[0,0];mplus=[0,0];mprod=[0,0];dual=[0,0]
    rows=[[R(0) for x in h] for sign in (1,-1)]
    for i in range(n):
        for j in range(i+1):
            mean=(U[i]+U[j])/2;prod=U[i]*U[j]
            lin=wx*mean+wy*prod;pot=h[i]+h[j]
            for k,s in enumerate((1,-1)):
                exponent=pot+s*lin
                kern=exponent.exp()
                rows[k][i]+=w[j]*kern
                if i!=j:rows[k][j]+=w[i]*kern
                mass=w[i]*w[j]*kern*(1 if i==j else 2)
                hsum[k]+=mass
                mplus[k]+=mass*mean
                mprod[k]+=mass*prod
                dual[k]+=mass*exponent
    ratio=[1-(1-eps)*sum(f[k]*rows[k][i]/hsum[k] for k in range(2)) for i in range(n)]
    ucap=max(x.upper() for x in ratio)/eps
    assert all(x>0 for x in ratio) and ucap<R('1.2'),(min(x.lower() for x in ratio),ucap)
    # The marginal residual divided by eps is a genuine probability law.
    rem=sum(wj*z*uj for wj,z,uj in zip(w,ratio,U))
    xa=(1-eps)*sum(s*f[k]*mplus[k]/hsum[k] for k,s in enumerate((1,-1)))+q*rem
    yc=(1-eps)*sum(s*f[k]*mprod[k]/hsum[k] for k,s in enumerate((1,-1)))+q*rem**2/eps
    cost=(1-eps)*sum(f[k]*(dual[k]/hsum[k]-hsum[k].log()) for k in range(2))+2*eps*ucap.log()
    Q=1-q*q
    B=-sum(z*z.log() for z in f)-R(2).log()-Q.log()/2+(-v*q*q+m*r*q*xa+v*q*yc)/Q+v*(1+q*q)*xa**2/(2*Q**2)
    z=B+conditional(q,xa,yc)-cost
    print('n,order,root-radius',n,order,rad,'residual ratio cap',ucap,'A',xa,'C',yc,'KL upper',cost,'excess lower',z,flush=True)
    required=R('.000003') if sys.argv[3]=='.758075' else R('.0000005')
    assert z>required and z<R('.000015'),z
    return z
if __name__=='__main__':test()
