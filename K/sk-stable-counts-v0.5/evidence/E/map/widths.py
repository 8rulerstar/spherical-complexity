"""Directed bounds on C minus the cap lower on nested intervals starting at ec."""
from pathlib import Path
from decimal import Decimal as D
import sys,csv
root=Path(__file__).absolute().parents[1]
sys.path.insert(0,str(root/'margin'));sys.path.insert(0,str(root/'field'))
from certify import P,params,zero
from field_rates import calculate
def upper_gap(x):
    e=P(x);t=zero(lambda t:t+params(t)[0]-2*e,'1','1.3')
    sigma=params(t)[2]-e.square()
    return sigma-calculate(x)[2]
def main():
    with (root/'map/widths.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e_lo','e_hi','upper_choice','gap_at_right_lo','gap_at_right_hi'))
        for x in ('.67214','.6722','.673','.675'):
            gap=upper_gap(x)
            assert gap.lower>0
            scale=D(10)**(gap.upper.adjusted()-4)
            good=(gap.upper//scale+1)*scale;wrong=good-2*scale
            assert gap.upper<good and gap.lower>wrong
            print(x,gap,'altered width below',wrong,'FAIL')
            w.writerow(('e_c',x,'annealed',gap.lower,gap.upper))
if __name__=='__main__':main()
