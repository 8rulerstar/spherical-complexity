"""Two interval evaluations of the point q=.8 and the local motion of the contact."""
from fractions import Fraction as F
from pathlib import Path
import sys
ROOT=Path(__file__).absolute().parents[2]
sys.path.insert(0,str(ROOT/'map'))
import contact
import alternate
from flint import arb as A, arb_mat, ctx
original_block=contact.block
def inspect(replay):
    ctx.prec=155 if replay else 140;ctx.cap=4
    contact.block=alternate.block if replay else original_block
    e,q=F('.70'),F('.8');ea,qa=contact.ball(e),contact.ball(q)
    x=[A(i) for i in ('.74474879443229','.2972608501094','.64379326059206','-.11327477222342')]
    h=contact.Hess(x,qa,ea)[0];p=h.inv()
    x0=[k.mid() for k in x]
    grad=contact.vec([v[0] for v in contact.rates(x0,qa,ea)[1]])
    dx=p*grad;x0=[(u-dx[i,0]).mid() for i,u in enumerate(x0)]
    radius=A('1e-14');box=[i+(-radius).union(radius) for i in x0]
    residue=p*contact.vec([v[0] for v in contact.rates(x0,qa,ea)[1]])
    err=arb_mat([[1 if i==j else 0 for j in range(4)] for i in range(4)])-p*contact.Hess(box,qa,ea)[0]
    for i in range(4):
        assert abs(residue[i,0])+sum(abs(err[i,j])*radius for j in range(4))<radius
    assert box[3]<0
    base=alternate.single(e) if replay else contact.single(e,e)[2]
    # Function value directly at the root enclosure, including the full baseline.
    val=contact.rates(box,qa,ea)[0][0]-2*base
    assert A('-.04013789950')<val<A('-.04013789948')
    assert val>A('-.04014')  # same evaluated exponent fails the shifted upper
    print('q=.8 e=.70, replay',replay,'Delta',val,'shifted upper -.04014 FAIL',flush=True)
    el,eh=F('.74564467728126'),F('.74564467728129')
    ql,qh=F('.747551290263'),F('.747551290269')
    de,dqq,_,xx=contact.enclose(el,eh,ql,qh)
    ls,gs,_=contact.single(el,eh)
    deps=2*(xx[3]-gs);slope=-deps/de
    assert de>0 and dqq<0 and deps>0
    assert slope<A('-.01') and slope>A('-.1')
    print('contact, replay',replay,'dDelta/de',de,'dDelta/depsilon',deps,'de_B/depsilon',slope,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    inspect(False);inspect(True)
