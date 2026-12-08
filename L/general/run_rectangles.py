"""Rebuild the fixed-degree certificates and require a full exact dyadic interval chain."""
import csv
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
TILES=ROOT/'tiles'
TILES.mkdir(exist_ok=True)
FLAGS=['-std=c++17','-O3','-fno-fast-math','-ffp-contract=off']
binary=ROOT/'rectangles'
def compile_checker():
    subprocess.run([os.environ.get('CXX','c++'),*FLAGS,str(ROOT/'rectangles.cpp'),'-o',str(binary)],check=True)
# The proposed endpoint is selected numerically; the C++ predicate checks
# T_p(u)>0 by directed arithmetic at every actual exterior tile.
import math
def root_candidate(p):
    def T(u):
        return math.log1p(u)/2-(2*u+3*u*u+2*u**3/p)/(4*(1+u)**2)
    lo,hi=p-3.,2.*p
    while T(hi)>0:hi *= 2
    for _ in range(60):
        m=(hi+lo)/2
        if T(m)>0:lo=m
        else:hi=m
    return lo

def outer_trial(p):
    return math.floor(4*root_candidate(p))/4-.25

degrees=list(range(4,101))
plan=[(p,.5,outer_trial(p)) for p in degrees]

def exact_chain(rows,lo,hi):
    if not rows:return False
    edge=lo
    for r in rows:
        a,b=F(r['u_lo']),F(r['u_hi'])
        if edge!=a or a>=b or F(r['maxima_rate_floor'])<=0:return False
        edge=b
    return edge==hi

def task(item):
    p,lo,hi=item
    out=TILES/f'p{p}-{lo:g}-{hi:g}.csv'
    start=time.monotonic()
    res=subprocess.run([str(binary),str(p),str(lo),str(hi),str(out)],capture_output=True,text=True)
    assert res.returncode==0,(p,lo,hi,res.stdout,res.stderr)
    with out.open() as f:rows=list(csv.DictReader(f))
    assert exact_chain(rows,F(lo),F(hi))
    k=len(rows)//2
    assert not exact_chain(rows[:k]+rows[k+1:],F(lo),F(hi))
    vals=res.stdout.split()
    return [p,lo,hi,len(rows),min(float(r['maxima_rate_floor']) for r in rows),
            vals[vals.index('nodes')+1],round(time.monotonic()-start,3)]

if __name__=='__main__':
    compile_checker()
    with (ROOT/'certified-ranges.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['p','u_left','u_right','parameter_cells','lower_floor','visited_q_nodes_including_attempts','wall_seconds'])
        with ThreadPoolExecutor(max_workers=4) as pool:
            for r in pool.map(task,plan):
                writer.writerow(r);f.flush();print(*r,flush=True)
