"""Slab coverage and outward endpoint values for the usable finite-slack lower exponents."""
from fractions import Fraction as F
import csv, math
import slab
import replay
P=slab.P
def lo(x):return math.nextafter(float(x.lower()),-math.inf)
def hi(x):return math.nextafter(float(x.upper()),math.inf)
def main():
    centers=list(csv.DictReader((P/'center.csv').open()))
    mids=list(csv.DictReader((P/'middle.csv').open()))
    with (P/'slabs.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('e_left','e_right','epsilon','center_panels','middle_panels','J_e_right_lo','J_e_right_hi','loss_at_right_lo','loss_at_right_hi','curvature_at_right_lo','curvature_at_right_hi'))
        for a,b,s in slab.BANDS:
            p=F(s);e=F(b)
            n=sum(F(r['epsilon'])==p for r in centers);h=sum(F(r['epsilon'])==p for r in mids)
            assert n>0 and h>0
            prm=slab.prm(e,p);j=prm[-1];J=replay.J(e,p)
            loss=slab.prm(e,F(0))[-1]-j
            assert j.overlaps(J) and loss.overlaps(replay.J(e,F(0))-J) and loss>0
            m,v=prm[:2];K=-v*slab.rat(p)*(2-v+m)/(2-v)
            assert K<0
            w.writerow((a,b,s,n,h,lo(j),hi(j),lo(loss),hi(loss),lo(K),hi(K)))
if __name__=='__main__':main()
