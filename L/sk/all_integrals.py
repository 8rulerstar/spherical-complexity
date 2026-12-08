"""Independently enclose all selected two-dimensional compact exponential integrals."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from fractions import Fraction as F
from time import perf_counter
import csv,sys,subprocess
from prepare import HERE,SOURCE,build

def run(jobs=5):
    _,keys=build()
    ref={}
    for name,bank in keys.items():
        for row in (SOURCE/f'integrals-{name}.txt').read_text().splitlines():
            i,lp,hp,lm,hm=row.split()
            ref[bank,int(i),1]=F(lp),F(hp)
            ref[bank,int(i),-1]=F(lm),F(hm)
    assert len(ref)==2692
    def proc(i):
        end=min(i+20,len(ref))
        data=subprocess.run(['./kernel',str(i),str(end)],cwd=HERE,text=True,stdout=subprocess.PIPE,check=True)
        return [r.split() for r in data.stdout.splitlines()]
    start=perf_counter()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows=[r for batch in pool.map(proc,range(0,len(ref),20)) for r in batch]
    duration=perf_counter()-start
    assert len(rows)==len(ref)
    total=0;max_width=F(0);overlap=0;seen=set()
    with (HERE/'normalizers.tsv').open('w') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow('bank row sign lo hi subrectangles'.split())
        for b,i,s,l,h,ct in rows:
            key=int(b),int(i),int(s)
            assert key not in seen
            seen.add(key)
            lower,upper=F(float(l)),F(float(h))
            old_lo,old_hi=ref[key]
            assert lower<=upper
            if lower<=old_hi and upper>=old_lo:overlap+=1
            else:print('DISJOINT',key,l,h,float(old_lo),float(old_hi))
            max_width=max(max_width,upper-lower)
            total+=int(ct)
            w.writerow([b,i,s,l,h,ct])
    # A deliberately shifted archival interval must fail the same overlap comparison.
    first=rows[0];q=tuple(map(int,first[:3]));l,h=map(float,first[3:5])
    old_lo,old_hi=ref[q];alter=F(1,100000)
    assert max(F(l),old_lo)<=min(F(h),old_hi)
    assert not max(F(l),old_lo+alter)<=min(F(h),old_hi+alter)
    msg=f'{overlap}/{len(ref)} enclosed normalizers overlap archived enclosures. {total} quadrature boxes; max log interval width {float(max_width):.9g}; wall {duration:.6f}s/{jobs} workers. Shifted first archival normalizer by 1e-5 rejected.\n'
    (HERE/'integrals-replay.txt').write_text(msg);print(msg,end='')
    assert overlap==len(ref)
if __name__=='__main__':run()
