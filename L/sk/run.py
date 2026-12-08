"""Replay and audit the entire endpoint cover, and deliberately weaken the proof inputs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter
import argparse, csv, subprocess,sys
from prepare import build,cover,HERE,SOURCE

def execute(argv):
    return subprocess.run(argv,check=True,cwd=HERE,stdout=subprocess.PIPE,text=True).stdout

def audit(jobs):
    begin=perf_counter()
    rows,_=build(verified=True)
    compile_start=perf_counter()
    execute(['clang++','-std=c++20','-O3','-ffp-contract=off','-fno-fast-math','endpoint.cpp','-o','endpoint'])
    work=perf_counter()
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        output=list(ex.map(lambda i: execute(['./endpoint',str(i)]).split(),range(len(rows))))
    end=perf_counter()
    assert [int(r[0]) for r in output]==list(range(109))
    assert cover([r[1:3] for r in output])
    for target, r in zip(rows,output):
        assert r[1:3]==target[:2] and int(r[3])==2*(int(r[4])+int(r[5]))-1
    with (HERE/'slabs.tsv').open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow('index q_lo q_hi nodes infeasible signed depth seconds'.split())
        writer.writerows(output)
    idx=next(i for i,(l,r,*_) in enumerate(rows) if float(l)<.9425<float(r))
    check=execute(['./endpoint',str(idx),'control'])
    assert 'shifted cap rejected' in check
    incomplete=[r[1:3] for r in output if int(r[0])!=73]
    assert not cover(incomplete)
    old=0
    for original in (SOURCE/'selected.txt').read_text().splitlines():
        old+=int((SOURCE/('translated-independent-'+original)).read_text().split()[2])
    assert old==747961
    notes=(f'Old tree {old} nodes. Fixed-multiplier alternate tree: {len(output)} slabs, '
           f'{sum(int(r[3]) for r in output)} nodes; '
           f'{sum(int(r[4]) for r in output)} infeasible, {sum(int(r[5]) for r in output)} signed leaves.\n'
           f'Cover wall seconds {end-work:.6f} using {jobs} workers. Compile {work-compile_start:.6f}s.\n'
           f'Actual omission of slab 73 rejected. '+check)
    print(notes,end='')
    (HERE/'replay.txt').write_text(notes)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--jobs',type=int,default=4)
    audit(parser.parse_args().jobs)
