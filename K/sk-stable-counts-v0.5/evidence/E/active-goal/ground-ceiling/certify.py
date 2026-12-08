"""Directed multistep physical Parisi recursion with exact integer convolutions."""
from pathlib import Path
from math import ceil, floor
import csv,sys
from flint import arb as A, fmpz_poly,ctx
ctx.prec=155
here=Path(__file__).resolve().parent
unit=10**40
rt2=A(2).sqrt();sqrtpi=(2*A.pi()).sqrt()
Phi=lambda z:(-z/rt2).erfc()/2
density=lambda z:(-z*z/2).exp()/sqrtpi
def ceilz(v): return int((v*unit).upper().ceil().unique_fmpz())
def floorz(v):return int((v*unit).lower().floor().unique_fmpz())
def read(num):
    with (here/f'trial-{num}.csv').open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==num and rows[0]['q_left']=='0.000000000000' and rows[-1]['q_right']=='1.000000000000'
    assert all(l['q_right']==r['q_left'] for l,r in zip(rows,rows[1:]))
    steps=[tuple(A(row[k]) for k in ('q_left','q_right','gamma')) for row in rows]
    assert all(hi>lo and a>0 for lo,hi,a in steps) and all(l[2]<r[2] for l,r in zip(steps,steps[1:]))
    return steps

def weights(v,a,h):
    sd=v.sqrt(); K=ceil(float(((9*sd+a*v)/h).upper()))+1
    U=[0]*(2*K+1);L=[0]*(2*K+1);M=[0]*(2*K+1)
    phi=density(A(0));tail=Phi(A(0))
    for j in range(K):
        z=(j+1)*h/sd;pn=density(z);tn=Phi(-z)
        prob=tail-tn; right=sd*(phi-pn)/h-j*prob
        assert right>0 and prob-right>0
        leftup,rotup,morelo=ceilz(prob-right),ceilz(right),floorz(prob+right)
        for s in (-1,1):
            U[K+s*j]+=leftup;U[K+s*(j+1)]+=rotup
            L[K+s*j]+=morelo;M[K+s*(j-1)]+=rotup
        phi,tail=pn,tn
    return K,fmpz_poly(U),fmpz_poly(L),fmpz_poly(M),2*(a*a*v/2).exp()*Phi((a*v-K*h)/sd)

def run(levels,den):
    st=read(levels);h=A(1)/den;N=5*den
    c0=A(0)
    lohi=[A(i)*h for i in range(N+1)]
    for j,(l,u,a) in reversed(list(enumerate(st))):
        v=u-l
        # Last interval has a closed positive Gaussian formula. Its nodes require no spatial interpolation.
        if j==len(st)-1:
            sd=v.sqrt()
            lohi=[a*v/2+((a*x).exp()*Phi(x/sd+a*sd)+(-a*x).exp()*Phi(-x/sd+a*sd)).log()/a for x in lohi]
        else:
            K,wu,wl,wm,tail=weights(v,a,h)
            inU=[];inL=[];end=lohi[-1].upper()
            def vals(i):
                if i<=N:
                    z=(a*lohi[i]).exp()
                    return ceilz(z),floorz(z)
                x=i*h
                return ceilz((a*(end+(i-N)*h)).exp()),floorz((a*(x+c0)).exp())
            for i in range(N+K+1):
                upper,lower=vals(i);inU.append(upper);inL.append(lower)
            U=fmpz_poly(inU[K:0:-1]+inU);L=fmpz_poly(inL[K:0:-1]+inL)
            high=U*wu;low=L*wl-U*wm
            values=[]
            for i in range(N+1):
                k=2*K+i
                ub=A(high[k])/unit**2+tail*A(inU[i])/unit
                lb=(A(low[k])/unit**2).max((a*(i*h+c0+a*v/2)).exp())
                assert lb>0 and not lb>ub
                values.append((lb.log()/a).lower().union((ub.log()/a).upper()))
            lohi=values
        c0+=a*v/2
    val=lohi[0]-sum(a*(u*u-l*l) for l,u,a in st)/4
    return val
if __name__=='__main__':
    n,den=map(int,sys.argv[1:3]);res=run(n,den)
    # Real shifted-cutoff tests on the same trial value, not on P itself.
    print(n,den,'ground trial',res,'interval',res.lower(),res.upper(),flush=True)
    if len(sys.argv)>=5:
        good,bad=map(A,sys.argv[3:5]);assert res<good and res>bad
        print('trial upper accepted at',good,'and excluded at',bad)
