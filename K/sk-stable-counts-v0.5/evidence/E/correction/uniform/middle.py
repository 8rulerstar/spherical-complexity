"""Transfer the hard-cap middle rectangle bound to positive variance slack."""
from fractions import Fraction as F
from pathlib import Path
import os,csv,sys
from multiprocessing import Pool
ROOT=Path(__file__).absolute().parents[2]
sys.path.insert(0,str(ROOT/'map'))
import alternate as alt
import cover as primary
from flint import arb as A

def run(row):
    el,eh,l,r=map(F,row[:4]);x=list(map(A,row[4:8]))
    val=alt.rectangle((el,eh,l,r,x))
    assert val<A('-4.5e-9')
    return float(val.upper())
def primary_run(row):
    el,eh,l,r=map(F,row[:4]);x=tuple(map(A,row[4:8]))
    m,v,M,k,g,j=primary.prm(el)
    a=primary.scalar(el,x);b=primary.scalar(eh,x)
    adj=a.union(b).upper()-a
    stack=[(l,r)];accepted=[]
    while stack:
        lo,hi=stack.pop();mid=(lo+hi)/2
        center=primary.ball(mid);box=primary.ball(lo).union(primary.ball(hi))
        ans=primary.upper(center,(m,v,M,k,g,j),x,False,1)[0]+adj+primary.upper(box,(m,v,M,k,g,j),x,False,2)[1]*(box-center)
        if ans<A('-1.1e-9'):
            accepted.append(float(ans.upper()));continue
        assert hi-lo>(r-l)/4096,(el,eh,lo,hi)
        stack.extend([(lo,mid),(mid,hi)])
    return len(accepted),max(accepted)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable asserts')
    with (ROOT/'map/middle-boxes.csv').open() as f:rows=list(csv.reader(f))[1:]
    assert len(rows)==6993
    assert alt.covers([tuple(map(F,r[:4])) for r in rows])==65
    with Pool(int(os.environ.get('CERT_WORKERS','3'))) as pool:
        bounds=list(pool.imap(run,rows,chunksize=24))
        other=list(pool.imap(primary_run,rows,chunksize=24))
    print("Owen replay",sum(n for n,u in other),"subrectangles, largest strict cap upper",max(u for n,u in other),flush=True)
    print('verified',len(rows),'compact boxes, largest hard-cap upper:',max(bounds))
    # Re-evaluate the envelope derivative on every box in the contact gap.
    hs=list(csv.reader((ROOT/'map/contact-boxes.csv').open()))[1:]
    boxes=[tuple(map(F,r[:4])) for r in hs if F(r[2])<F(r[3])]
    assert len(boxes)==1024
    with Pool(int(os.environ.get('CERT_WORKERS','3'))) as pool:
        ders=list(pool.imap(alt.local,boxes,chunksize=8))
    mind=min(x for x,y in ders)
    assert mind>.70760 and max(y for x,y in ders)<-.0952
    print('contact boxes',len(boxes),'profile slope lower',mind)
    # A larger fixed variance offset does allow positive excess at a subcritical energy.
    # The two-real-comparison point control below is independent of that witness.
    e,q=F('.74564469'),F('.747551290266')
    _,_,_,x=alt.contact.enclose(e,e,q,q,tiny=True)
    val=alt.contact.rates(x,alt.ball(q),alt.ball(e))[0][0]-2*alt.single(e)
    assert val>A('9e-9')
    print('extend strict negative comparison to .74564469: FAIL, actual pair excess',val)
