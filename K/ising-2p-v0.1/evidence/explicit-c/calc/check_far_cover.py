"""Check that completed far c-boxes (cbox lines) cover [9/16,1] without gaps (review rv_explicit_c.md required item 1).
Reads ../logs/far_*.log except far_b_killed.log. Prints each log's header params and the union of cbox c-intervals."""
import glob, os, re, sys
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__))
hdr=re.compile(r'c in \[([0-9.e-]+),([0-9.e-]+)\] (\d+) boxes, q from ([0-9.]+), e from ([0-9.]+)')
cb=re.compile(r'^cbox \d+ c=\[([0-9.e-]+),([0-9.e-]+)\].*?boxes=(\d+) min_lb=([0-9.e+-]+)')
ivs=[]; bad=[]
for f in sorted(glob.glob(os.path.join(HERE,'../logs/far_*.log'))):
    b=os.path.basename(f)
    if b in ('far_b_killed.log','far_mini_queue.log'): continue
    txt=open(f).read().splitlines()
    h=[hdr.search(l) for l in txt if hdr.search(l)]
    if not h: print(b,'NO HEADER'); continue
    if len(set(x.groups() for x in h))>1: bad.append((b,'HEADERS','several different headers'))
    clo,chi,nc,qa,e1=h[0].groups()
    qa_need = 11/64 if float(chi)<=19/32 else 9/32   # near QN: 3/16 for c<19/32, 5/16 otherwise; QA<QN needed
    if float(clo)<19/32<float(chi): bad.append((b,'QA','c range straddles 19/32'))
    rows=[cb.match(l) for l in txt if cb.match(l)]
    print(f'{b}: c=[{clo},{chi}] NC={nc} QA={qa} E1={e1} done={len(rows)}/{nc}'+('' if len(rows)==int(nc) else '  INCOMPLETE'))
    if float(e1)!=0.5: bad.append((b,'E1',e1))
    if float(qa)!=qa_need: bad.append((b,'QA',qa))
    for r in rows:
        lo,hi=float(r.group(1)),float(r.group(2)); ivs.append((lo,hi,b,float(r.group(4))))
        if not (float(clo)<=lo<hi<=float(chi)): bad.append((b,'cbox outside header c range',lo,hi))
        if float(r.group(4))<=0: bad.append((b,'min_lb',r.group(4)))
ivs.sort()
cur=9/16; gaps=[]
for lo,hi,b,_ in ivs:
    if lo>cur: gaps.append((cur,lo))
    cur=max(cur,hi)
if cur<1.0: gaps.append((cur,1.0))
print('cboxes',len(ivs),'covered up to',cur)
print('GAPS',[(F(a).limit_denominator(4096),F(b).limit_denominator(4096)) for a,b in gaps] or 'none')
print('BAD',bad or 'none')
print('min over cboxes of min_lb', min(x[3] for x in ivs) if ivs else None)
