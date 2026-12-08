"""Serialize independent finite enclosures of all trial polynomial coefficients."""
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
from math import inf,nextafter
import json
from law import cc_bin,binr,iv,cc
from prepare import HERE,SOURCE,build

def Ipair(bounds):
    return iv.mpf([cc_bin(bounds[0]).a,cc_bin(bounds[1]).b])
def print_bounds(z):
    return ' '.join(repr(x) for x in binr(z))
def do():
    law=json.loads((HERE/'one-law.json').read_text())
    _,keys=build()
    with (HERE/'kernel-inputs.txt').open('w') as out:
        print(*law['lo'],*law['hi'],file=out)
        for row in law['nodes']:print(*row,file=out)
        log2=iv.ln(cc(2))
        for j in range(64):print(print_bounds(iv.exp(j*log2/64)),file=out)
        moments=list(map(Ipair,law['moments']))
        alpha=cc('.7')/iv.sqrt(Ipair(law['variance']))
        for name,idx in keys.items():
            for i,line in enumerate((SOURCE/f'planes-{name}.txt').read_text().splitlines()):
                row=line.split()
                w=list(map(cc,row[2:10]))
                sl,sprod=map(cc,row[10:12])
                offset=2*Ipair(law['log_Z'])+2*sum(w[j]*moments[j+1] for j in range(8))
                for s,guide in [(1,row[-2]),(-1,row[-1])]:
                    coeff=list(map(Ipair,law['cbase']))
                    for j in range(8):coeff[j+1]+=w[j]
                    coeff[1]+=s*sl*alpha/2
                    d=s*sprod*alpha**2
                    shift=float((cc(guide)+offset).mid)
                    vals=[idx,i,s,repr(shift)]+[print_bounds(z) for z in [offset,d,*coeff]]
                    print(*vals,file=out)
if __name__=='__main__':do()
