"""Transport one feasible two-field coupling in energy and the two Jacobi constraints."""
from flint import arb as B, ctx
from pathlib import Path
import re

ctx.prec = 120
directory = Path(__file__).parent
audit = (directory/'audit.log').read_text().splitlines()[0]


def saved(label):
    center,radius = re.search(r' '+label+r' \[([.0-9]+) \+/- ([0-9.e+-]+)\]',audit).groups()
    return B(center,B(radius))


v,A,C,K = [saved(k) for k in ('v','A','C','KL')]
q = B('.97')
seed_j = B('.00167852328',B('4.65e-12'))
a0 = B('-.125739')


def score(m,a,tau,derivative=False):
    norm = lambda x:(x-1-x.log())/2
    f = (1+q)/2
    Q = 1-q*q
    r = v.sqrt()
    b0 = (-f*f.log()-(1-f)*(1-f).log()-B(2).log()-Q.log()/2+
          v*q*(C-q)/Q+m*r*q*A/Q+v*(1+q*q)*A*A/(2*Q*Q))
    axes = []
    for sign in [1,-1]:
        den = 1+sign*q
        diagonal = sign*r*A/den
        radius = 1+sign*C-A*A/den
        offset = A*A*(m+diagonal)/den+2*diagonal*radius
        length_sq = (sign*m*A+r*(1+sign*C))**2/den
        axes.append((radius,diagonal,offset,length_sq))
    rp,tp,dp,bp = axes[0]
    rm,tm,dm,bm = axes[1]
    lm=B('-.0033')
    lp=(2*a-dp-dm-rm*lm)/rp
    vp=(2*(v+a*a+tau)-bp-bm-rp*(tp+lp)**2-rm*(tm+lm)**2-rm)/rp
    assert vp>0
    if derivative:
        lp_dot=-A*A*(1/(1+q)+1/(1-q))/rp
        norms_dot=2*A*((m*A+r*(1+C))/(1+q)-(-m*A+r*(1-C))/(1-q))
        vp_dot=(-norms_dot-2*rp*(tp+lp)*lp_dot)/rp
        return r*q*A/Q-lp*lp_dot/2-(1-1/vp)*vp_dot/2
    return b0-K+a*a/2+2*norm(tau)-(lm*lm+lp*lp)/4-norm(vp)


def single(e,a,tau):
    return seed_j+B('.7578')**2-e*e+(a0*a0-a*a)/4-(tau-1-tau.log())/2


def root(ea,eb,a,tau):
    fun = lambda e:score(2*e,a,tau)
    l,r = B(ea),B(eb)
    assert fun(l)<0<fun(r)
    for j in range(55):
        mid=(l+r)/2
        f=fun(mid)
        if f<0: l=mid
        elif f>0: r=mid
        else: break
    return l,r


if __name__=='__main__':
    for tau in ['.97','.98','.99','1','1.01']:
        for a in ['-.12','-.125739','-.13','-.135']:
            ex=score(B('1.516'),B(a),B(tau))
            j=single(B('.758'),B(a),B(tau))
            print('a,tau',a,tau,'translated J',j,'q=.97 witness',ex)
    assert score(B('1.5156').union(B('1.516')),a0,B('.99'),True)>0
    l,r=root('.7578','.758',a0,B('.99'))
    assert r-l < B('1e-6')
    print('sign-change bracket of this one score only',l,r)
    assert score(B('1.516'),a0,B('.99'))>B('.0001249')
    assert score(B('1.516'),a0,B('.99'))<B('.0001251')
