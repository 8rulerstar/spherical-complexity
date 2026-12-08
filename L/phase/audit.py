"""Rebuild both independent certificates, run controls and compare to archived data."""
import ast
import csv
from fractions import Fraction as F
import json
from pathlib import Path
import re
from subprocess import run
import sys
from time import perf_counter

BASE=Path(__file__).resolve().parent


def archived_ball(s):
    m=re.fullmatch(r'\[([.0-9e+-]+) \+/- ([.0-9e+-]+)\]',s)
    assert m, s
    center,radius=map(F,m.groups())
    return center-radius,center+radius


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    records={}
    for name in ['ground','degree']:
        start=perf_counter()
        r=run([sys.executable,'-B',name+'.py'],cwd=BASE,text=True,capture_output=True,check=True)
        wall=perf_counter()-start
        records[name]=ast.literal_eval(r.stdout.strip())
        records[name]['wall_seconds_including_startup']=wall
    qline=(BASE/'prior-ground.txt').read_text().splitlines()[0]
    assert qline.startswith('q ') and 'dyadic leaves' in qline
    old_q=archived_ball(qline[2:qline.index(' dyadic')])
    q=tuple(map(F,records['ground']['q']))
    assert q[0]<=old_q[0]<=old_q[1]<=q[1]
    with (BASE/'prior-phase.csv').open() as f:
        old={int(r['p']):archived_ball(r['archived_ball']) for r in csv.DictReader(f)}
    with (BASE/'degree-results.csv').open() as f:
        fresh={int(r['p']):(F(r['critical_c_lower']),F(r['critical_c_upper'])) for r in csv.DictReader(f)}
    assert set(old)==set(fresh)==set(range(4,100)) and len(old)==96
    for p,(a,b) in fresh.items():
        assert max(a,old[p][0])<=min(b,old[p][1]), p
    records['agreement']={'ground_contact_intersection':True,'degree_intersections':len(fresh)}
    records['previous']=json.loads((BASE/'prior-timing.json').read_text())
    (BASE/'results.json').write_text(json.dumps(records,indent=2)+'\n')
    print(json.dumps(records,indent=2))


if __name__=='__main__':
    main()
