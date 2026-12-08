from decimal import Decimal as D
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import rescue
P=Path(__file__).parent
def main():
    bounds=[]
    for i in range(94,98):
        l=D(i)/100;h=D(i+1)/100
        if (P/f'tile-{l}-{h}.log').exists():continue
        key=f't{l}_{h}';tag=f'frozen-{key}'
        ss=(P/f'integrals-{key}.txt').read_text().splitlines()
        tt=(P/f'planes-{key}.txt').read_text().splitlines()
        n=min(len(tt),len(ss))
        assert n>0
        for d,arr in [('planes',tt),('integrals',ss)]:
            (P/f'{d}-{tag}.txt').write_text('\n'.join(arr[:n])+'\n')
        for j in range(4):
            low=l+j*D('.0025');high=low+D('.0025');bounds.append((low,high))
            a=['0.9','0.93','0.945','0.96','0.975','0.985','0.99',tag]
            (P/f'slab-seed-{low}-{high}.log').write_text('SEED '+f'{low} {high} 0 0 0 '+' '.join(a)+'\n')
    with ProcessPoolExecutor(4) as pool:list(pool.map(rescue.go,bounds))
if __name__=='__main__':main()
