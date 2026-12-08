"""Independently audit the exact rational rectangles and stored strict/weak bounds."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import csv

def covers(rows):
    xs=sorted({x for a,b,c,d,t in rows for x in (a,b)})
    if not xs or xs[0]!=0 or xs[-1]!=1:return False
    for l,r in zip(xs,xs[1:]):
        intervals=sorted((c,d) for a,b,c,d,t in rows if a<=l and r<=b)
        if not intervals or intervals[0][0]!=0 or intervals[-1][1]!=1:return False
        if any(y[1]!=v[0] for y,v in zip(intervals,intervals[1:])):return False
    return True

def main():
    groups=defaultdict(list)
    with Path(__file__).with_name("finite-ranges.csv").open() as handle:
        for row in csv.DictReader(handle):
            p,sign=int(row['p']),int(row['sign'])
            name=(p,row['branch'],sign)
            L,R=map(F,(row['parameter_lo'],row['parameter_hi']))
            a,b,c,d,t=map(F,[row[k] for k in ['x_lo','x_hi','parameter_fraction_lo','parameter_fraction_hi','Bernstein_upper']])
            assert 0<=a<b<=1 and 0<=c<d<=1 and 0<=L<R
            assert t<0 or (sign==-1 and p%2==1 and L==0 and t==0)
            groups[name].append((a,b,c,d,t))
    assert len(groups)==28
    for group,rows in groups.items():
        assert covers(rows)
        assert not covers(rows[1:])
    print(f"{len(groups)} exact parameter tilings checked, all {len(groups)} removals failed.")
if __name__=='__main__':
    assert __debug__
    main()
