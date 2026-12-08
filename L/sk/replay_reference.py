"""Re-test reference leaves. Reading the archived split symbols requires only the standard library."""
from concurrent.futures import ThreadPoolExecutor
import csv,gzip,subprocess,time,sys
from prepare import HERE,cover

def worker(it):
    i,line=it
    l,r,tree=line.split()
    assert set(tree)<=set('qsxye')
    tree=tree.translate(str.maketrans({'s':'L','e':'L'}))
    result=subprocess.run(['./endpoint',str(i),'reference'],input=f'{l} {r} {tree}\n',
                          cwd=HERE,check=True,text=True,stdout=subprocess.PIPE)
    row=result.stdout.split()
    assert int(row[1])==len(tree) and int(row[2])==tree.count('L')
    return row

def replay(jobs=4):
    t=time.perf_counter()
    with gzip.open(HERE/'reference-tree.gz','rt') as src:
        lines=src.read().splitlines()
    assert len(lines)==109 and cover([x.split()[:2] for x in lines])
    with ThreadPoolExecutor(max_workers=jobs) as ex: rows=list(ex.map(worker,enumerate(lines)))
    path=HERE/'reference-leaves.tsv'
    with path.open('w') as out:
        wr=csv.writer(out,delimiter='\t',lineterminator='\n')
        wr.writerow('slab reference_nodes reference_leaves extra_nodes independently_infeasible independently_signed seconds'.split())
        wr.writerows(rows)
    sums=[sum(int(z[j]) for z in rows) for j in range(1,6)]
    assert sums[0]==747961 and sums[1]==(747961+109)//2
    assert sums[2]%2==0 and sums[1]+sums[2]//2==sums[3]+sums[4]
    print('Reference geometry: %d nodes; %d old leaves independently covered with %d supplementary child nodes; %d infeasible and %d signed final leaves.'%tuple(sums))
    print(f'Wall time {time.perf_counter()-t:.6f} seconds ({jobs} processes).')
if __name__=='__main__':replay()
