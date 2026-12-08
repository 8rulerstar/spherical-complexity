from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from decimal import Decimal as D
import sys
from translate_independent import certify,bank
p=Path(__file__).parent
def check(f):
    row=f.read_text().split()
    assert row[0]=='PASS'
    z=certify(D(row[1]),D(row[2]),bank(row[6:]))
    (p/f'translated-independent-{f.name}').write_text(f'{row[1]} {row[2]} {z}\n')
    return f.name,z
if __name__=='__main__':
    tiles=[p/name for name in (p/'selected.txt').read_text().splitlines()]
    if '--fresh' not in sys.argv:tiles=[f for f in tiles if not (p/f'translated-independent-{f.name}').exists()]
    with ProcessPoolExecutor(5) as pool:
        for f,n in pool.map(check,tiles):print(f,n,flush=True)
