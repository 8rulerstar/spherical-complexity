"""Directed actual-pair values with the allowed variance slack changed in place."""
import csv,sys,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from flint import arb_mat
import replay
import slab
import alternate as alt
import contact
A=alt.A
alt.ctx.prec=160;alt.ctx.cap=5
def score(e,p,q):
    ee,ep,qq=map(replay.rat,(e,p,q))
    def gradients(x):
        f,d=contact.rates(x,qq,ee)
        return f[0]+2*x[3]*ep,[y[0]+(2*ep if i==3 else 0) for i,y in enumerate(d)]
    start=list(slab.try_par(e,q,p))
    def vector(y):return arb_mat([[w] for w in y])
    for _ in range(3):
        jac=contact.Hess(start,qq,ee)[0]
        v=jac.solve(vector(gradients(start)[1]))
        start=[(y-v[i,0]).mid() for i,y in enumerate(start)]
    small=A('2e-15');x=[y+(-small).union(small) for y in start]
    B=contact.Hess(start,qq,ee)[0].inv()
    H=contact.Hess(x,qq,ee)[0]
    residual=B*vector(gradients(start)[1]);h=arb_mat(np.eye(4,dtype=int).tolist())-B*H
    for i in range(4):
        assert abs(residual[i,0])+small*sum(abs(h[i,j]) for j in range(4))<small
    assert x[3]<0
    return gradients(x)[0]-2*replay.J(e,p)
def run():
    baseline=contact.block
    with (slab.P/'controls.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['e','q','epsilon','required_sign','primary_lo','primary_hi','replay_lo','replay_hi'])
        for ev,qv,s0,s1 in [('.7456','.7968','.001','.01'),('.74564','.75336','.0001','.001'),
                          ('.745644','.74814','.00001','.0001'),('.74564467','.747557','.00000001','.000001')]:
            for s,sgn in ((s0,-1),(s1,1)):
                vals=[]
                for block in [baseline,alt.block]:
                    contact.block=block
                    val=score(F(ev),F(s),F(qv))
                    assert sgn*val>0
                    vals.extend([math.nextafter(float(val.lower()),-math.inf),math.nextafter(float(val.upper()),math.inf)])
                assert max(vals[0],vals[2])<min(vals[1],vals[3])
                w.writerow([ev,qv,s,sgn,*vals])
                print(ev,qv,s,'strictly negative comparison',('PASS' if sgn<0 else 'FAIL'),vals,flush=True)
    contact.block=baseline
def contact_slope():
    # Joint equations are Delta=0 and its q derivative = 0. The q derivative drops
    # out of the derivative of the value at the critical point.
    base=contact.block
    a,b,l,r=map(F,('.74564467728126','.74564467728129','.747551290263','.747551290269'))
    for kernel in (base,alt.block):
        contact.block=kernel
        de,curve,_,x=contact.enclose(a,b,l,r)
        dg=2*(x[3]-contact.single(a,b)[1])
        slope=-dg/de
        assert curve<0 and de>0 and A('-.023248996')<slope<A('-.023248995')
        print('finite-contact derivative in variance slack',slope,'d_e',de,'d_epsilon',dg,'q curvature',curve)
    contact.block=base

if __name__=='__main__':
    run()
    contact_slope()
