"""Alternative small-overlap cover, with a complex-radius tail and factored row pressure."""
import sys
from math import factorial
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Rat
from flint import arb as I, arb_series as Series, ctx
from curvature import gate, quadratic, minus_squares, m, v, a, tau
import rows
ctx.prec=134;ctx.cap=14
qcap=Rat(1,100); cap=Rat(3,40)
mean=I('1.5156').union(m) if '--translated' in sys.argv else (m.union(I('1.5161')) if '--up' in sys.argv else m)

def real(x):return I(x.numerator)/x.denominator

def iv(pair):return real(pair[0]).union(real(pair[1]))

def split(cell):
    j=max(reversed(range(len(cell))),key=lambda i:cell[i][1]-cell[i][0]); lo,hi=cell[j];mid=(lo+hi)/2
    assert hi-lo>Rat(1,10**11)
    return [cell[:j]+(sub,)+cell[j+1:] for sub in ((lo,mid),(mid,hi))]

def sup_gate():
    # On the complex disc |w|<=1/2, all real direction components have absolute value <=1.
    rho=I('.5');rv=v.sqrt();lam=abs(a*(2/tau-1)/2);eta=abs((1-1/tau)/2)
    n=rho**2/(1-rho); rr=1+rho+n;d=rv*rho/(1-rho)
    diag=n*(mean+d)+2*d*rr;l=(mean*rho+rv*(1+rho))**2/(1-rho)+d*d*rr
    assert 4*eta*rr<1
    return lam*diag+eta*l-(1-2*eta*rr).log()/2+(rr*(lam+2*eta*d))**2/(1-4*eta*rr)

def center(c):
    rv=v.sqrt(); M=max(abs((rows.single.L-m)/rv),abs((rows.single.b-m)/rv)).upper(); C=sup_gate(); params=quadratic(m=mean)
    counts=Counter();worst=-1.; n=0
    for axis,side in ((1,1),(2,-1),(2,1),(3,-1),(3,1)):
        dom=[(Rat(0),cap),(Rat(0),Rat(1)),(Rat(-1),Rat(1)),(Rat(-1),Rat(1))];dom[axis]=(Rat(side),Rat(side));todo=[tuple(dom)]
        while todo:
            A=todo.pop();n+=1;h,z,x,y=map(iv,A)
            if h*z>real(qcap):counts['outside']+=1;continue
            h2=h*h; zz=z*z; Q=1-h2*zz
            row2=(-v*zz+mean*rv*z*x+v*z*y)*zz/Q+v*x**2*zz*(3-h2*zz)/(2*Q**2)+z**4/(6*Q)
            f=Series([I(0),I(1)],prec=12);F=gate(f*z,f*x,f*y,m=mean)
            extra=2*sum(F[j]*h**(j-2) for j in (4,6,8,10))
            extra+=2*C*h**10*2**12/(1-4*h2)
            # log x <= x-1: odd degree moments carry the frequency difference q=hz.
            xp=[x**j for j in range(15)];yp=[y**j for j in range(15)]; rn=I(0)
            for j in range(3,14):
                moment=sum(co*xp[i]*yp[j-i] for i,co in enumerate(c[j]))
                rn+=moment*(z if j%2 else 1)*h**(j-2+j%2)
            j=14; moment=sum(co*xp[i]*yp[j-i] for i,co in enumerate(c[j]))
            rn+=moment.upper()*h**12*(h.upper()*(2*M*abs(x).upper()+M**2*abs(y).upper())).exp()
            upper=minus_squares(z,x,y,params)+h2*row2+extra+rn
            if upper<I('-.000007'):
                counts['accept']+=1;worst=max(worst,float(upper.upper()))
            else:todo.extend(split(A))
    assert n==2*sum(counts.values())-5
    print('independent complex radius .5 bound',C,'nodes',n,counts,'upper',worst,flush=True)
    return n,counts

def outer(mu):
    M=max(abs((rows.single.L-m)/v.sqrt()),abs((rows.single.b-m)/v.sqrt())).upper()
    fac=[factorial(i) for i in range(27)]
    @lru_cache(None)
    def factored(i,j):
        alpha=I(i)/1000;beta=I(j)/1000
        a24=(abs(alpha)*M).exp()*abs(alpha)**24*mu[24]/fac[24]
        ap=[alpha**k/fac[k] for k in range(24)]
        bk=[beta**k/fac[k] for k in range(26)]
        Mpow=I(1); su=I(0)
        for k in range(26):
            mk=sum(t*mu[k+l] for l,t in enumerate(ap))+I(0,(a24*Mpow).upper());Mpow*=M
            su+=bk[k]*mk**2
        tail=(2*abs(alpha)*M+abs(beta)*M*M).exp()*abs(beta)**26*mu[26]**2/fac[26]
        return (su+tail).log().upper()
    chunks=[(Rat(-1),-cap),(-cap,cap),(cap,Rat(1))];qint=(Rat(0),qcap)
    todo=[(qint,X,Y) for i,X in enumerate(chunks) for j,Y in enumerate(chunks) if (i,j)!=(1,1)]
    counts=Counter();n=0;worst=-1
    while todo:
        A=todo.pop();n+=1;q,x,y=map(iv,A); Q=1-q*q
        k=x*x/Q; yy=y+q*k
        if k>1 or abs(yy)>1-k:
            counts['outside']+=1;continue
        S=(1-k)**2+yy**2; MD=mean*k+2*v.sqrt()*x*(yy-q)/Q
        G=a*a/2+tau-1-tau.log()
        if S>0:G-=(MD-a)**2/(2*S)
        base=q**4/(6*Q)+(-v*q*q+mean*v.sqrt()*q*x+v*q*y)/Q+v*(1+q*q)*x*x/(2*Q**2)+G
        if base < x*x or base<y*y/(2*(1+mu[4])):
            counts['info']+=1;continue
        i=max(-248,min(248,round(float(x.mid())*960)));j=max(-202,min(202,round(float(y.mid())*960)))
        pos,neg=factored(i,j),factored(-i,-j)
        capval=base-2*I(i)*x/1000-I(j)*y/1000+(pos+neg+q*(pos-neg))/2
        if capval<0:
            counts['plane']+=1;worst=max(worst,float(capval.upper()));continue
        todo.extend(split(A))
    assert n==2*sum(counts.values())-8
    print('independent factored pressure nodes',n,counts,'upper',worst,flush=True)
    return n,counts

if __name__=='__main__':
    mu=rows.moments(49,n=27,cells=84)
    a1,c1=center(rows.coeffs(mu,14));a2,c2=outer(mu)
    counts=(a1,c1['accept'],c1['outside'],a2,c2['info'],c2['plane'],c2['outside'])
    expected=(717,278,83,428,113,98,7) if '--translated' in sys.argv else (585,232,63,428,113,98,7)
    if '--up' in sys.argv:expected=(629,244,73,428,113,98,7)
    assert counts==expected
    assert quadratic(m=mean,tau=I(1))[-1]>I('.006')
    print('mean enclosure',mean,'central coefficient',quadratic(m=mean)[-1])
    print('altered unit bond has positive central saddle',quadratic(m=mean,tau=I(1))[-1])
