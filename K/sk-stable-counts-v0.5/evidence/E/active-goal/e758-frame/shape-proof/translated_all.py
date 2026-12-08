from translate import *
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
P=Path(__file__).parent
def run(f):
    t=f.read_text().split();assert t[0]=='PASS'
    z=check(t[1],t[2],t[6:],A('-1e-10'),2000000)
    if z[0]:(P/f'translated-{f.name}').write_text(f'{t[1]} {t[2]} {z[2]}\n')
    return f.name,z
if __name__=='__main__':
    refs=[P/x for x in (P/'selected.txt').read_text().splitlines()] if (P/'selected.txt').exists() else sorted(P.glob('tile-*.log'))
    with ProcessPoolExecutor(4) as pool:
        for f,z in pool.map(run,[f for f in refs if not (P/f'translated-{f.name}').exists()]):print(f,z,flush=True)
