"""Sk ground-energy trial enclosed by midpoint sums on the whole real line."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from flint import arb as A, ctx

ctx.prec = 100
HERE = Path(__file__).absolute().parent
TRIALS = HERE.parent / 'ground-ceiling'
TINY = np.finfo(float).tiny


def up(x):
    return np.nextafter(float(x.upper()), np.inf)


def down(x):
    return np.nextafter(float(x.lower()), -np.inf)


def dot_bounds(values, kernels, radius, previous):
    """Roundoff cover for a nonnegative direct dot-product convolution."""
    maximum_terms = len(kernels)
    assert maximum_terms < 1000000 and len(values)<2000000
    # gamma_(2m+2) for arbitrary ordering, sufficiently below 1e-9 here.
    assert (2*maximum_terms+2)*2**-53 < 5e-10
    dots = np.convolve(values, kernels[::-1], mode='full')
    assert np.min(values)>=0 and np.min(kernels)>=0
    assert np.max(values)<1e9 and np.max(kernels)<1e9
    assert np.all(np.isfinite(dots)) and np.max(dots)<1e15
    pos = dots[radius:radius+previous+1]
    neg = np.zeros(previous+1)
    stop = min(radius,previous)
    neg[:stop+1] = dots[radius-np.arange(stop+1)]
    # An absolute allowance also covers product/partial-sum underflow,
    # including systems that flush subnormals. All operands are <1e9 below.
    return pos,neg


def nonnegative_ball(x):
    return max(0.,down(x)),up(x)


def kernel_pair(c,variance,step,radius):
    shifted = c*variance
    scale = step/(2*A.pi()*variance).sqrt()
    lo = np.empty(2*radius+1);hi = np.empty_like(lo)
    for i in range(-radius,radius+1):
        dist = i*step-shifted
        wi = scale*(-dist**2/(2*variance)).exp()
        lo[i+radius],hi[i+radius] = nonnegative_ball(wi)
    return lo,hi


def next_step(data,previous,radius,variance,c,step,supremum,next_layer=None):
    lower,upper=data
    vlo=np.empty_like(lower);vhi=np.empty_like(upper)
    for j in range(len(vlo)):
        vlo[j]=max(0.,down((c*A(float(lower[j]))).exp()))
        vhi[j]=up((c*A(float(upper[j]))).exp())
    assert np.max(vhi)<1e9
    vlo[0] *= .5
    vhi[0] *= .5
    kl,kh = kernel_pair(c,variance,step,radius)
    pl,nl = dot_bounds(vlo,kl,radius,previous)
    ph,nh = dot_bounds(vhi,kh,radius,previous)
    # c*variance + 10 standard deviations fit inside the sampled kernel.
    assert radius*step > c*variance+10*variance.sqrt()
    tail = 2*(c*supremum).exp()*(A(10)/A(2).sqrt()).erfc()
    quadrature = step**2/(4*variance)
    if next_layer is not None:
        w,C = next_layer
        strip = w.sqrt()/(2*(1+C*w.sqrt()))
        analytic_error = 2*(strip**2/(2*variance)+(c/C)*strip**2/(2*w)).exp()/(
            (2*A.pi()*strip/step).exp()-1)
        assert analytic_error>0
        quadrature=min(quadrature.upper(),analytic_error.upper())
    assert quadrature < A('.001')
    afterlo=np.empty(previous+1);afterhi=np.empty_like(afterlo)
    for j in range(previous+1):
        reflect=(-2*c*j*step).exp()
        lp=A(float(pl[j]))+reflect*A(float(nl[j]))
        hp=A(float(ph[j]))+reflect*A(float(nh[j]))
        ll=(lp * (1-A('1e-9'))-A('1e-275'))/(1+quadrature)
        hh=(hp * (1+A('1e-9'))+A('1e-275')+tail)/(1-quadrature)
        assert ll>0
        afterlo[j]=down(c*variance/2+ll.log()/c)
        afterhi[j]=up(c*variance/2+hh.log()/c)
    # |x| + new_sup dominates every unknown spatial tail by folded-normal mgf.
    new_sup=supremum+c*variance/2+variance.sqrt()
    return (afterlo,afterhi),new_sup


def terminal_step(c,variance,step,size):
    lo=np.empty(size+1)
    hi=np.empty(size+1)
    spread=(2*variance).sqrt()
    for j in range(size+1):
        x=step*j
        term1=(-(x+c*variance)/spread).erfc()/2
        term2=(-2*c*x).exp()*((x-c*variance)/spread).erfc()/2
        score=c*variance/2+(term1+term2).log()/c
        lo[j]=down(score)
        hi[j]=up(score)
    return (lo,hi),c*variance/2+variance.sqrt()


def run(levels,den,analytic):
    step=A(1)/den
    path=TRIALS/f'trial-{levels}.csv'
    with path.open() as source:
        rows=list(csv.DictReader(source))
    assert len(rows)==levels
    masses=[A(row['gamma']) for row in rows]
    endpoints=[A(rows[0]['q_left'])]+[A(row['q_right']) for row in rows]
    assert rows[0]['q_left']=='0.000000000000' and rows[-1]['q_right']=='1.000000000000'
    assert all(row['q_right']==nxt['q_left'] for row,nxt in zip(rows,rows[1:]))
    assert all(c>0 for c in masses) and all(b>a for a,b in zip(masses,masses[1:]))
    variances=[b-a for a,b in zip(endpoints,endpoints[1:])]
    assert all(v>0 for v in variances)
    radii=[math.ceil(up((c*v+10*v.sqrt())/step))+1 for c,v in zip(masses,variances)]
    lengths=np.cumsum([0]+radii)
    data=(np.zeros(lengths[-1]+1),np.zeros(lengths[-1]+1))
    supremum=A(0)
    for i in reversed(range(levels)):
        if analytic and i==levels-1:
            data,supremum = terminal_step(masses[i],variances[i],step,int(lengths[i]))
        else:
            upcoming=(variances[i+1],masses[i+1]) if analytic else None
            data,supremum = next_step(data,int(lengths[i]),radii[i],variances[i],
                                      masses[i],step,supremum,upcoming)
        print('step',i,'n',len(data[0]),'zero',data[0][0],data[1][0],flush=True)
    action=sum((c*(b*b-a*a)/4 for c,a,b in zip(masses,endpoints,endpoints[1:])),A(0))
    lo=A(float(data[0][0]))-action
    hi=A(float(data[1][0]))-action
    print('levels',levels,'denominator',den,'trial',down(lo),up(hi),flush=True)
    ceiling='.76317' if analytic and levels>=16 else '.7632'
    assert hi<A(ceiling),(lo,hi)
    assert lo>A('.76314'),(lo,hi)
    def test(candidate):
        return hi<A(candidate)
    assert test(ceiling) and not test('.76314')
    print('computed lower endpoint excludes deliberately lowered .76314 trial ceiling',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('levels',type=int,default=11,nargs='?')
    parser.add_argument('den',type=int,default=1600,nargs='?')
    parser.add_argument('--analytic',action='store_true')
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('The enclosures require assertions.')
    run(args.levels,args.den,args.analytic)
