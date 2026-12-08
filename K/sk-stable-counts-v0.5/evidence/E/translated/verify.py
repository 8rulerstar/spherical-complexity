"""Outward endpoint checks for translation intervals. See PROOF.md."""
from fractions import Fraction as F
from pathlib import Path
from bisect import bisect_left
import csv, gzip, importlib.util, math, sys
sys.dont_write_bytecode=True
here=Path(__file__).absolute().parent
source=here.parent/'pair-law/positive/verify.py'
sys.path.insert(0,str(source.parent))
sp=importlib.util.spec_from_file_location('margin_gate',source)
pos=importlib.util.module_from_spec(sp);sp.loader.exec_module(pos)
base,A,rat=pos.base,pos.A,pos.rat

def parameters(e,b,v):
    def residual(t):
        s=base.normal(t)/base.cdf(t)
        return (1-s*(t+s))/(t+s)**2-v/(2*e-b)**2
    left,right=F(1),F(3)
    assert residual(rat(left))>0 and residual(rat(right))<0
    for _ in range(72):
        middle=(left+right)/2
        value=residual(rat(middle))
        if value>0:left=middle
        elif value<0:right=middle
        else:raise ArithmeticError('ambiguous sign')
    t=rat(left).union(rat(right));s=base.normal(t)/base.cdf(t)
    beta=(t+s)/(2*e-b)
    l=b*beta**2+t*beta-e;g=(1-beta**2)/2
    J=(2*base.cdf(t)).log()-beta.log()+(1-t*s-v)/2-e**2
    assert g<0 and J>0
    return 2*e,v,4*e**2+v,l,g,J

def verify(rows,record):
    e,b,v=[A(rows[0][k]) for k in ('e','b','v')];pos.b=b
    prm=parameters(e,b,v);J=prm[-1]
    qs=[F(r['q']) for r in rows]
    vals=[tuple(A(r[k]) for k in ('plus','minus','lam','gam')) for r in rows]
    def trial(q):
        i=bisect_left(qs,q)
        if qs[i]==q:return vals[i]
        w=rat((q-qs[i-1])/(qs[i]-qs[i-1]))
        return tuple(a+w*(b-a) for a,b in zip(vals[i-1],vals[i]))
    records=[]
    def cover(lo,hi,center,depth=0):
        cell=rat(lo).union(rat(hi));mid=(lo+hi)/2
        try:
            if center:bound=2*base.upper(cell,prm,None,True,3)[2]
            else:
                pars=trial(mid);x=rat(mid)
                bound=base.upper(x,prm,pars,False,1)[0]+base.upper(cell,prm,pars,False,2)[1]*(cell-x)
            passes=bound.is_finite() and bound<0
        except (ValueError,ArithmeticError,ZeroDivisionError):passes=False
        if passes:
            records.append((lo,hi,'curvature' if center else 'excess',math.nextafter(float(bound.upper()),math.inf)));return
        if depth>=26:raise ArithmeticError((rows[0],lo,hi))
        cover(lo,mid,center,depth+1);cover(mid,hi,center,depth+1)
    cover(F(0),F('.002'),True)
    for i in range(1,499):cover(F(i,500),F(i+1,500),False)
    cover(F('.998'),F('.9994'),False)
    assert records[0][0]==0 and records[-1][1]==F('.9994') and all(a[1]==b[0] for a,b in zip(records,records[1:]))
    assert base.entropy(A('.0003'))<J
    for box in records:record.writerow([rows[0]['family'],rows[0]['side'],*box])
    base.altered_pair_control(prm)
    q=F('.779');args=list(trial(q))
    before=base.upper(rat(q),prm,args,False,1)[0]
    args[0]+=A('.3')
    after=base.upper(rat(q),prm,args,False,1)[0]
    assert before<0 and after>0
    label=rows[0]['family'],rows[0]['side']
    print(label,'J',J,'leaves',len(records),'shift mutant',after,flush=True)
    return [*label,rows[0]['e'],rows[0]['b'],rows[0]['v'],math.nextafter(float(J.lower()),-math.inf),math.nextafter(float(J.upper()),math.inf),len(records)]
if __name__=='__main__':
    assert __debug__
    with (here/'trials.csv').open() as f:rows=list(csv.DictReader(f))
    keys=list(dict.fromkeys((r['family'],r['side']) for r in rows))
    assert len(keys)==12
    with gzip.open(here/'endpoint-boxes.csv.gz','wt') as f,(here/'certified-segments.csv').open('w') as g:
        w,out=csv.writer(f),csv.writer(g);w.writerow(('family','side','q_lo','q_hi','quantity','upper'))
        out.writerow(('family','side','e','b','v','J_lo','J_hi','leaves'))
        for key in keys:
            subset=[r for r in rows if (r['family'],r['side'])==key]
            assert len(subset)==505
            out.writerow(verify(subset,w));g.flush()
