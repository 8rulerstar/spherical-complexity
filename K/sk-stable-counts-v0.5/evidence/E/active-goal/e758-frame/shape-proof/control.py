from decimal import Decimal as D
from pathlib import Path
import global_box as gb
p=Path(__file__).parent
q='.9425'
if __name__=='__main__':
    choices=[]
    for f in p.glob('tile-*.log'):
        t=f.read_text().split()
        if t[0]=='PASS' and D(t[1])<=D(q)<=D(t[2]):choices.append(t)
    if not choices:
        ks=sorted([f.name[10:-4] for f in p.glob('integrals-*.txt') if f.name.startswith('integrals-t0.94') and len(f.read_text().splitlines())>0])
    else:ks=min(choices,key=lambda t:int(t[4]))[6:]
    assert ks
    r=gb.check(q,q,ks,gb.A('-1e-10'),200000);assert r[0],r
    s=gb.check(q,q,ks,gb.A('-.0005'),200000);assert not s[0],s
    print('checked cap -1e-10, shifted cap -.0005',r,s)
