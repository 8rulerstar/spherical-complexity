"""Join the signed scalar, lower and global-upper results with outward endpoints."""
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from pathlib import Path
import csv

root = Path(__file__).resolve().parent
q18 = D('1e-18')

def load(path, key):
    with (root / path).open() as f:
        rows = list(csv.DictReader(f))
    indexed = {D(row[key]):row for row in rows}
    assert len(indexed)==len(rows)==5
    return indexed

def out18(value, up):
    return value.quantize(q18,rounding=ROUND_CEILING if up else ROUND_FLOOR)

def assemble():
    scalars = load('numbers/bounds.csv','e')
    lower = load('numbers/improved.csv','e')
    global_upper = load('strict/parameters.csv','energy')
    depths = list(map(D, ('.675','.68','.69','.70','.72')))
    assert set(depths)==scalars.keys()==lower.keys()==global_upper.keys()
    rows = []
    for e in depths:
        s,l,g = scalars[e],lower[e],global_upper[e]
        ulo,uhi,cap = map(D,(s['U_lo'],s['U_hi'],s['Jcap_hi']))
        llo,lhi,wlo,whi = map(D,(l['lower_lo'],l['lower_hi'],l['width_lo'],l['width_hi']))
        decrement = D(g['decrement'])
        assert cap < llo <= lhi < ulo-decrement < ulo < uhi
        assert ulo-lhi<=whi and uhi-llo>=wlo
        assert uhi-ulo<=D('1e-28') and lhi-llo<=D('1e-28') and whi-wlo<=D('1e-28')
        rows.append((str(e),ulo,uhi,llo,lhi,wlo,whi,decrement,out18(llo,False),out18(uhi-decrement,True),out18(whi-decrement,True)))
    with (root/'comparison.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['e','U_lo','U_hi','finite_lower_lo','finite_lower_hi','U_minus_lower_lo','U_minus_lower_hi','global_upper_decrement','typical_lower_floor','typical_upper_ceiling','bracket_width_ceiling'])
        writer.writerows(rows)
    for row in rows:
        e,ulo,uhi,llo,lhi,wlo,whi,g,lower_floor,upper_ceil,width_ceil=row
        print(e,format((ulo+uhi)/2,'.18f'),format((llo+lhi)/2,'.18f'),format((wlo+whi)/2,'.18f'),lower_floor,upper_ceil,width_ceil)

if __name__=='__main__':
    assert __debug__
    with localcontext() as ctx:
        ctx.prec=65
        assemble()
