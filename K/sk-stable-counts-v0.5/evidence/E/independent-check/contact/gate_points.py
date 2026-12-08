"""Compare the same physical q and e under the two variance caps."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
here=Path(__file__).absolute().parent
sys.path.insert(0,str(here.parents[1]/'correction/cover'))
import controls
import alternate
from flint import arb as A,ctx
def main():
    old=controls.contact.block
    ctx.prec=160;ctx.cap=5
    rows=[]
    for es,qs in [('.74492','.79'),('.74531','.79'),('.75','.83')]:
        for eps in ('0','.01'):
            scores=[]
            for kernel in (old,alternate.block):
                controls.contact.block=kernel
                dat=controls.score(F(es),F(eps),F(qs));scores.append(dat)
            assert scores[0].overlaps(scores[1])
            val=scores[0].union(scores[1])
            if es=='.74492' or (es=='.74531' and eps=='0'): assert val<0
            else: assert val>0
            rows.append((es,qs,eps,val))
            print('e',es,'q',qs,'epsilon',eps,'excess',val,flush=True)
    controls.contact.block=old
    target=rows[-2][-1];shifted=A('.00398703')
    assert target>shifted and abs(target-A('.003987673'))<A('.000001')
    print('control strict upper .00398703 at e=.75, q=.83, epsilon=0 FAIL',target,flush=True)
    with (here/'gate-points.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e','q','epsilon','excess_ball'))
        w.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    main()
