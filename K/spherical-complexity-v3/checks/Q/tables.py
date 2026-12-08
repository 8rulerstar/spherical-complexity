"""Combine outward-rounded certified endpoints with the physical stationary predictions."""
import csv
import sys
from decimal import Decimal as D, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
from flint import arb
from lower_cert import Trial
from thin import trial as scalar_trial
import json

root=Path(__file__).resolve().parent
def by_e(file):
    with file.open() as f: return {D(r['E']):r for r in csv.DictReader(f)}
def fixed(x,rounding):
    return x.quantize(D('1e-15'),rounding=rounding)
def rate_lower(ball):
    # Use a safe grid value and verify its direction with the original enclosure.
    approx=D(ball.mid().str(31,radius=False))
    value=fixed(approx,ROUND_FLOOR)
    assert ball>arb(str(value))
    return value
def main():
    o=by_e(root.parent/'O/spectral-grid.csv')
    phys=by_e(root.parent/'O/comparison.csv')
    old=by_e(root.parent/'P/bounds.csv')
    rows=list(csv.DictReader((root/'upper_inputs.csv').open()))
    dec={(D(r['E']),int(r['k'])):D(r['decrement']) for r in rows}
    trials=json.loads((root/'lower_trials.json').read_text())
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['E','bands','lower_down','upper_up','width_up','improvement_against_P_outward_width','P_width_to_Q_width_ratio','FRSB_numeric_12'])
    oldrow={}
    for trial in trials:
        e=D(trial[0]); k=len(trial[3])+1
        lo=rate_lower(Trial(trial).J)
        u=D(o[e]['U_all'])+D('1e-20')-dec[e,k]
        hi=fixed(u,ROUND_CEILING)
        true_upper=scalar_trial(arb(str(e)))[0]-arb(str(dec[e,k]))
        assert true_upper<arb(str(hi)) and true_upper>arb(str(hi-D("1e-15")))
        width=hi-lo
        prior=D(old[e]['width_up'])
        value=D(phys[e]['FRSB_12'])
        assert 0<width<prior and lo<value-D('5e-13')<value+D('5e-13')<hi
        if k==4: assert oldrow[e][0]<lo<hi<oldrow[e][1]
        oldrow[e]=lo,hi
        writer.writerow([e,k,lo,hi,width,prior-width,round(prior/width,4),value])
    assert len(dec)==len(trials)==6 and len(oldrow)==3
if __name__=='__main__': main()
