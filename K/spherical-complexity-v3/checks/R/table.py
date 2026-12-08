"""Outward-rounded global bounds and separate numerical versus certified comparisons."""
from pathlib import Path
from decimal import Decimal as D, ROUND_CEILING
import csv,sys
from flint import arb
root=Path(__file__).resolve().parent
Q=root.parent/'Q'
sys.path.insert(0,str(Q))
from thin import trial

def ceiling(val,digits):
    z=D(val.upper().str(45,radius=False)).quantize(D(digits),rounding=ROUND_CEILING)
    assert val < arb(str(z)) and val > arb(str(z-D(digits)))
    return z
def main():
    with (Q/'physical.csv').open() as f:
        phys={r['E']:r for r in csv.DictReader(f) if r['steps']=='4'}
    with (Q/'bounds.csv').open() as f:
        old={r['E']:r for r in csv.DictReader(f) if r['bands']=='4'}
    with (root/'upper_trials.csv').open() as f: cuts=list(csv.DictReader(f))
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['energy','scalar_cuts','lower_from_Q','upper_R','width','old_upper_minus_upper_R','certified_epsilon_relative_to_A4','continuous_KDK_numeric_from_O','upper_R_minus_continuous_numeric'])
    for row,loss in zip(cuts,['1.86750e-8','4.70364e-7','3.42253e-6'],strict=True):
        e=row['E']; U=trial(arb(e))[0]; hi=ceiling(U-arb(loss),'1e-15')
        old_hi=D(old[e]['upper_up']); lo=D(old[e]['lower_down'])
        kdk=D(old[e]['FRSB_numeric_12'])
        assert hi<old_hi and lo<kdk<hi
        A4=arb(phys[e]['stationary_action_numeric'])+arb(0,'1e-20')
        eps=ceiling(arb(str(hi))-A4,'1e-15')
        out.writerow([e,len(row['widths'].split()),lo,hi,hi-lo,old_hi-hi,eps,kdk,hi-kdk])
if __name__=='__main__': main()
