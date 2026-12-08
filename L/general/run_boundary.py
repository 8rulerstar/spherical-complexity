"""Cover all exterior contacts from the fixed-width table to W_p; certify W_p below the far endpoint."""
import csv
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
import math
import subprocess
from mpmath import iv
from run_rectangles import binary,compile_checker,root_candidate,outer_trial
R=Path(__file__).resolve().parent
def job(p):
    lower=outer_trial(p)
    upper=math.ceil(4096*root_candidate(p))/4096
    assert lower>p-3
    w=iv.mpf(upper);test=iv.log(1+w)/2-(2*w+3*w*w+2*w**3/p)/(4*(1+w)**2)
    assert test<0
    out=R/'contact-tiles'/f'p{p}.csv'
    res=subprocess.run([str(binary),str(p),str(lower),str(upper),str(out),'--contact'],check=True,capture_output=True,text=True)
    with out.open() as f:rows=list(csv.DictReader(f))
    def covers(rows):
        if not rows:return False
        a=F(lower)
        for r in rows:
            if F(r['u_lo'])!=a or F(r['u_hi'])<=a:return False
            a=F(r['u_hi'])
        return a==F(upper)
    assert covers(rows) and not covers(rows[1:])
    return p,lower,upper,len(rows),res.stdout.split()[-3]
if __name__=='__main__':
    compile_checker()
    iv.dps=50
    (R/'contact-tiles').mkdir(exist_ok=True)
    with (R/'boundary-ranges.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['p','u_left','dyadic_upper_beyond_W','cells','q_nodes_with_attempts'])
        with ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(job,range(4,101)):
                w.writerow(row);f.flush()
    print('Continuous contact collars up to W_p passed for p=4,...,100.')
