"""Build table of deduced lower exponents from the paired endpoint certificates."""
from fractions import Fraction as F
from pathlib import Path
import csv,math
from translations import make
from flint import arb as A
P=Path(__file__).absolute().parent
def read(p):
    with (P/p).open() as f:return list(csv.DictReader(f))
def down(y):return math.nextafter(float(y.lower()),-math.inf)
def up(y):return math.nextafter(float(y.upper()),math.inf)
with (P/'segments.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['family','L','R','right_margin','k0','J_R_lo','J_R_hi','J_L_lo','J_L_hi','primary_panels_L','primary_panels_R','replay_panels_L','replay_panels_R'])
    for family in ('0','1','2','3','4'):
        cs=[];counts=[]
        for side in ('left','right'):
            cfg,_=make(family,side)
            l,g,k,M,v,Y,j=cfg['parameters'](False);ji=cfg['parameters'](True)[-1]
            assert j.overlaps(ji);cs.append((cfg,j))
            tag='altered' if (family,side)==('0','left') else cfg['tag']
            sizes=[]
            for mode in ('primary','replay'):
                r=read(tag+'-'+mode+'.csv');prev=F(0)
                for t in r:
                    assert prev==F(t['q_lo'])<F(t['q_hi']) and float(t['upper'])<0;prev=F(t['q_hi'])
                assert prev==F(cfg['stop']);sizes.append(len(r))
            counts.append(sizes)
        lc,jl=cs[0];rc,jr=cs[1]
        assert (jr+A(rc['e'])**2-A(lc['e'])**2).overlaps(jl)
        w.writerow([family,lc['e'],rc['e'],rc['b'],float(k),down(jr),up(jr),down(jl),up(jl),counts[0][0],counts[1][0],counts[0][1],counts[1][1]])
