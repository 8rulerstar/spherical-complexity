"""Outward bracket for the pure sextic spherical ground constant."""
from flint import arb, ctx
ctx.prec=200
def theta(z):
    b=arb(30); r=6*z
    u=2/(r+(r*r-4*b).sqrt())
    return (1-arb(6).log())/2+b*u**2/2-u.log()-z*z/2

if __name__=='__main__':
    left,right=arb('1.9586659989'),arb('1.958666')
    assert theta(left)>0>theta(right)
    # Independent primitive of the ABAC GOE rate, evaluated relative to the edge.
    e0=2*(arb(5)/6).sqrt()
    def alt(e):
        t=e/e0
        return arb(5).log()/2-e**2/5-(t*(t*t-1).sqrt()-(t+(t*t-1).sqrt()).log())
    for z in (left,right):
        assert (theta(z)-alt(z)).contains(0)
    assert 6/arb(30).sqrt()<e0
    assert not theta(arb('1.958665'))<0
    print('Pure 6-spin bracket (1.9586659989,1.958666); theta',theta(left).str(12),theta(right).str(12),'; reduced upper rejected.')
