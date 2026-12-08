"""Continuous exterior of the finite-overlap contact at variance slack .01."""
from pathlib import Path
from fractions import Fraction as F
from multiprocessing import Pool
from collections import defaultdict
import os,csv,sys
P=Path(__file__).absolute().parent
E=P.parents[1]
sys.path.insert(0,str(E/'correction/cover'))
import slab
import replay
EL,EH=F('.74517515'),F('.74517518')
QL,QH=F('.786'),F('.791')
START=F('.6721329758');EPS=F('.01');END=F('.998')
def center():
    slab.P=P;slab.BANDS=[(str(float(START)),str(float(EH)),'.01')]
    slab.centers()
    replay.P=P;replay.BANDS=slab.BANDS;replay.centers()
def target(a):
    return [(F('.1'),QL),(QH,END)] if a>=EL else [(F('.1'),END)]
def verify_tile(records):
    active=set();ev=defaultdict(list)
    for i,row in enumerate(records):
        p,a,b,l,r=map(F,row[:5])
        assert START<=a<b<=EH and p==EPS and F('.1')<=l<r<=END
        ev[a].append((i,True));ev[b].append((i,False))
    ends=sorted(ev);assert ends[0]==START and ends[-1]==EH and EL in ev
    for a,b in zip(ends,ends[1:]):
        for i,start in ev[a]:
            if start:active.add(i)
            else:active.remove(i)
        intervals=sorted((F(records[i][3]),F(records[i][4])) for i in active)
        j=0
        for left,right in target(a):
            while left<right:
                l,r=intervals[j];assert l==left and r<=right
                left=r;j+=1
        assert j==len(intervals)
    return len(ends)-1
def horizontal_cover(records):
    """Sweep rational overlap intervals, checking consecutive energy endpoints."""
    events = defaultdict(list)
    for number, record in enumerate(records):
        slack, a, b, left, right = map(F, record[:5])
        assert slack == EPS and START <= a < b <= EH and F('.1') <= left < right <= END
        events[left].append((number, True, (a, b)))
        events[right].append((number, False, (a, b)))
    cuts = sorted(events)
    assert cuts[0] == F('.1') and cuts[-1] == END and QL in cuts and QH in cuts
    live = {}
    for q in cuts[:-1]:
        for index, active, span in events[q]:
            if active:
                live[index] = span
            else:
                del live[index]
        frontier = START
        for a, b in sorted(live.values()):
            assert a == frontier, 'Gap or overlap in an energy slice'
            frontier = b
        assert frontier == (EL if QL <= q < QH else EH), 'Incorrect end of energy slice'
    return len(cuts) - 1

def middle():
    es=sorted(set(slab.cuts(START,F('.745'),F('.003'))+[EL,EH]))
    qs=sorted(set(slab.cuts(F('.1'),END,F('.008'))+[QL,QH]))
    jobs=[(a,b,l,r,EPS) for a,b in zip(es,es[1:]) for l,r in zip(qs,qs[1:]) if not(a>=EL and QL<=l<QH)]
    rows=[]
    with Pool(int(os.environ.get('COVER_THREADS','4'))) as pool:
        for part in pool.imap(slab.middle,jobs,chunksize=5):rows.extend(part)
    count=verify_tile(rows)
    with (P/'exterior.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('epsilon','e_lo','e_hi','q_lo','q_hi','z_plus','z_minus','l','g','upper_display'));w.writerows(rows)
    print('rows',len(rows),'energy strips',count,'largest upper',max(r[-1] for r in rows),flush=True)
def replay_middle():
    with (P/'exterior.csv').open() as f:rows=list(csv.reader(f))[1:]
    count=verify_tile(rows)
    bands=horizontal_cover(rows)
    assert len(rows)==4395 and count==29 and bands==423
    # Apply the identical coverage check to an archive with a missing rectangle.
    try:
        horizontal_cover(rows[:len(rows)//2]+rows[len(rows)//2+1:])
    except AssertionError as exc:
        print('Deleted exterior rectangle rejected:', exc)
    else:
        raise RuntimeError('Incomplete cover accepted')
    with Pool(int(os.environ.get('COVER_THREADS','4'))) as pool:
        leaves=sum(pool.imap(replay.check_mid,rows,chunksize=7))
    tail=min(replay.J(START,EPS).lower(),replay.J(EH,EPS).lower())-replay.entropy(replay.rat(F('.001')))
    assert tail>replay.A('.01091')
    print('independent verified subboxes',leaves,'energy strips',count,'overlap strips',bands,'Hamming margin',tail)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    {'center':center,'middle':middle,'replay':replay_middle}[sys.argv[1]]()
