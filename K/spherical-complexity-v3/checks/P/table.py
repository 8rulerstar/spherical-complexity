"""Outward table endpoints; compare independent O data at the very same energy."""
import csv
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path
from flint import arb as I
from fixed_cert import PARAMETERS,constants

root=Path(__file__).resolve().parent
def load(name):
    with (root.parent/'O'/name).open() as f:
        return {D(row['E']):row for row in csv.DictReader(f)}
def quant(x,direction):
    return x.quantize(D('1e-15'),rounding=direction)

def make():
    spec,rep=load('spectral-grid.csv'),load('comparison.csv')
    old=['.0598349198912716132810826','.0377961505449242544504053','.0101935484700187030422410']
    certified=['.06083427185738641856','.04045120838362641742','.01822567911178405592']
    print('E,prior_lower_down,lower_down,upper_up,width_up,FRSB_numeric_12,FRSB_minus_lower_approx,upper_minus_FRSB_approx')
    for par,j0,j in zip(PARAMETERS,old,certified,strict=True):
        e=D(par[0]); o=spec[e]; kdk=rep[e]
        rate=constants(*(I(x) for x in par[:4]))[2]
        assert rate>I(j)
        old_lo,lo=(quant(D(x),ROUND_FLOOR) for x in (j0,j))
        # O grid is rounded to 20 decimal places. The uncertainty padding
        # also covers a last-place truncation in that input.
        raw_hi=D(o['U_all'])+D('1e-20')
        hi=quant(raw_hi-(D('2e-8') if e==D('1.63') else 0),ROUND_CEILING)
        v=D(kdk['FRSB_12'])
        assert old_lo<lo<v-D('5e-13')<v+D('5e-13')<hi
        print(','.join(map(str,[e,old_lo,lo,hi,hi-lo,v,v-lo,hi-v])))
if __name__=='__main__': make()
