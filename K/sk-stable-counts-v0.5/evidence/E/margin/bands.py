"""Uniform widths on short closed intervals with left endpoint on the boundary."""
from decimal import Decimal
from pathlib import Path
import csv
from certify import I,P,zero,params
D=Decimal
base=Path(__file__).absolute().parent
tc=zero(lambda x:x+params(x)[0]+params(x)[1]-2,'1','1.2')
s,_,g=params(tc);ec=(tc+s)/2
top=g-ec.square()
def right(e):
    e=P(e)
    t=zero(lambda x:params(x)[1]-2+2*e,'1','1.2')
    s,v,g=params(t)
    assert (2*e-t-s).lower>0
    return g-e.square()
def width(e):return top-right(e)
def fits(e,cap):return width(e).upper<D(cap)
if __name__=='__main__':
    tests=[('.67214','.000019','.000015'),('.6722','.000167','.000165'),('.673','.0022','.0021')]
    with (base/'bands.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('left','right','uniform_upper','uniform_lower','width_upper'))
        for e,good,bad in tests:
            s=right(e);gap=width(e)
            print(e,top.upper,s.lower,gap,flush=True)
            assert fits(e,good) and not fits(e,bad) and gap.lower>D(bad)
            w.writerow(('e_c',e,top.upper,s.lower,gap.upper))
