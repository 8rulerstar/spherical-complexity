"""Outward-rounded upper and lower entropy bounds at explicit larger overlaps."""
from witness import A,ctx,integral,product,run

ctx.prec=280

def entropy(pol,mu,order,clip,m):
    # The centering of the upper clipping is nonpositive and exceeds -.01.
    # clip_moments checks that the upper endpoint lies below clip + .01.
    # Checking both endpoints uses a [-m-.01,clip+.01] enclosure.
    low=-m-A('.01')
    top=clip+A('.01')
    bins=24
    cells=[]
    for i in range(bins):
        l=low+(top-low)*i/bins
        h=low+(top-low)*(i+1)/bins
        x=l.union(h)
        cells.append([A(1),x,x**2])
    floor=A(1)
    for x in cells:
        for y in cells:
            density=1+sum(c*x[i]*y[j] for (i,j),c in pol.items())
            floor=floor.min(density.lower())
    assert floor>A('.005'), floor
    # Integral Taylor remainder for phi''(t)=(1+t)^{-1}.
    # The last retained degree is odd, so the remainder is nonnegative.
    assert order%2==0 and order>=4
    power=pol
    phi=A(0)
    for k in range(2,order):
        power=product(power,pol)
        phi+=(-1)**k*integral(power,mu)/(k*(k-1))
    even=integral(product(power,pol),mu)
    assert even>0
    upper=even/(order*(order-1)*floor)
    return phi+A(0).union(upper)

CASES=(
    ('.675','.01','5',16,'3.2361823559e-10','3.2361823561e-10'),
    ('.72','.025','5',16,'3.30071527e-8','3.30071534e-8'),
    ('.72','.05','5',16,'5.15286e-7','5.15593e-7'),
    ('.72','.075','5',16,'1.21941e-6','2.92451e-6'),
)

def clears(excess,cutoff):
    return excess>A(cutoff)

if __name__=='__main__':
    assert __debug__ and len(CASES)==4
    for e,q,clip,degree,low,high in CASES:
        atom,excess=run(e,A(q),A(clip),degree,entropy)
        assert clears(excess,low) and excess<A(high)
        if e=='.72' and q=='.075':
            assert not clears(excess,'3e-6') and excess<A('3e-6')
            print('Mutated lower bound 3e-6 rejected by the entire interval for the same trial.')
        print('depth',e,'q',q,'clip',clip,'order',degree,'pair excess in',low,high,flush=True)
