"""Two exactly prescribed field marginals. Sign the finite-overlap entropy trial."""
from math import comb
from flint import arb as A
from quartic import saddle,DEPTHS,ctx

ctx.prec=240
CLIP=A(7)
ORDER=20
q=A('.001')

def cdf(t):return (-t/A(2).sqrt()).erfc()/2

def clip_moments(m,t,alpha,clip=CLIP,order=ORDER):
    # x is the physical field minus m. z is the centered upper clipping of x.
    mu=t/alpha.sqrt()-m
    low=-m
    denom=cdf(t)
    def density(x):
        return (alpha/(2*A.pi())).sqrt()*(-alpha*(x-mu)**2/2).exp()/denom
    mass=(cdf((clip-mu)*alpha.sqrt())-cdf(-t))/denom
    tail=cdf(-(clip-mu)*alpha.sqrt())/denom
    assert (mass+tail-1).contains(0) and tail>0
    dl,dr=density(low),density(clip)
    un=[mass,mu*mass+(dl-dr)/alpha]
    for j in range(2,2*order+1):
        un.append(mu*un[-1]+((j-1)*un[-2]+low**(j-1)*dl-clip**(j-1)*dr)/alpha)
    raw=[a+clip**j*tail for j,a in enumerate(un)]
    shift=raw[1]
    mom=[sum(comb(j,i)*(-shift)**(j-i)*raw[i] for i in range(j+1)) for j in range(len(raw))]
    xtail=mu*tail+dr/alpha
    mixed1=un[2]+clip*xtail
    mixed2=un[3]+clip**2*xtail-2*shift*mixed1
    assert mom[0].contains(1) and mom[1].contains(0)
    mom[0],mom[1]=A(1),A(0)
    assert -clip-A('.01')<low-shift and clip-shift<clip+A('.01')
    return mom,[A(0),mixed1,mixed2]

def add(*terms):
    result={}
    for terms0,weight in terms:
        for key,value in terms0.items():result[key]=result.get(key,0)+weight*value
    return result

def product(left,right):
    result={}
    for (j,k),x in left.items():
        for (u,v),y in right.items():
            key=(j+u,k+v)
            result[key]=result.get(key,0)+x*y
    return result

def integral(pol,mu):
    return sum(x*mu[j]*mu[k] for (j,k),x in pol.items())

def phi_expectation(pol,mu,cap):
    power=pol
    phi=A(0)
    for j in range(2,ORDER+1):
        power=product(power,pol)
        phi+=(-1)**j*integral(power,mu)/(j*(j-1))
    rem=cap**(ORDER+1)/(ORDER*(ORDER+1)*(1-cap))
    return phi+A(0,rem.upper())

def run(e,overlap=q,clip=CLIP,order=ORDER,entropy=None):
    q=overlap
    m,t,alpha,v,u,_=saddle(e)
    d=2-m
    atom=u/(u+d)
    assert atom>q
    mu,mixed=clip_moments(m,t,alpha,clip,order)
    one={(0,0):1};linear={(1,0):1,(0,1):1};inter={(1,1):1}
    a0=d/v
    h=add((linear,a0),(inter,a0*a0))
    hh=product(h,h)
    cond_l={(j,0):sum(hh.get((j,k),0)*mu[k] for k in range(3)) for j in range(3)}
    cond_r={(k,j):val for (j,k),val in cond_l.items()}
    W=add((hh,1),(cond_l,-1),(cond_r,-1),(one,integral(hh,mu)))
    assert integral(W,mu).contains(0)
    # Coefficients enforce both signed means and signed product exactly.
    a=d/(mixed[1]*(1-q*q))
    b=(d*d-q*q*integral(W,mixed)/2)/(mixed[1]**2)
    assert (2*a*mixed[1]*(1-q*q)-2*d).contains(0)
    assert (b*mixed[1]**2+q*q*integral(W,mixed)/2-d*d).contains(0)
    ent=A(0)
    for sign in (-1,1):
        pol=add((linear,q*(sign-q)*a),(inter,sign*q*b),(W,q*q/2))
        if entropy is None:
            cap=sum(abs(z)*(clip+A('.01'))**(j+k) for (j,k),z in pol.items())
            assert cap<A('.09')
            cost=phi_expectation(pol,mu,cap)
        else:
            cost=entropy(pol,mu,order,clip,m)
        ent+=(1+sign*q)*cost/2
    spin=-((1+q)*q.log1p()+(1-q)*(-q).log1p())/2
    diag=d*d*q*q/((1-q*q)*v)
    off=d*d*q/((1-q*q)*v)
    ig=-(-2*diag+diag**2-off**2).log1p()/2
    pair=spin-(-q*q).log1p()/2+ig-ent
    return atom,pair
if __name__=='__main__':
    assert __debug__ and len(DEPTHS)==5
    for e in DEPTHS:
        atom,excess=run(e)
        assert excess>A('3e-14')
        print(e,'q',q,'atom',atom,'feasible excess',excess,'per q^4',excess/q**4,flush=True)
        if e=='.675':
            assert excess<A('4e-14')
            print('stronger lower threshold 4e-14 fails for this same feasible trial')
