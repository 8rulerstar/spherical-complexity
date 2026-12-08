"""Verify the contiguous core coverage and its independent polynomial replay."""
from pathlib import Path
from decimal import Decimal as D
from global_box import A,check
import sys
base=Path(__file__).parent
def main(top,rerun):
    top=D(top)
    slabs=sorted((D(t[1]),D(t[2]),t) for p in base.glob('slab-*.log') if (t:=p.read_text().split())[0]=='PASS' and D(t[1])<top)
    assert slabs and slabs[0][0]==D('.04') and slabs[-1][1]==top
    assert all(left[1]==right[0] for left,right in zip(slabs,slabs[1:]))
    ind={}
    for log in ['independent-macro.log','independent-extra.log']:
        f=base/log
        if f.exists():
            for row in f.read_text().splitlines():
                l,r,n=row.split();ind[D(l),D(r)]=int(n)
    keys=set();leaves=0;nodes=0
    for l,r,row in slabs:
        keys.update(row[6:])
        assert int(row[4])==2*int(row[3])-1 and int(row[5])>0
        if rerun:
            result=check(str(l),str(r),row[6:],A('-1e-9'),350000)
            assert result==(True,*map(int,row[3:6])),(l,r,result,row)
        leaves+=int(row[3]);nodes+=int(row[4])
        assert ind[l,r]>0
    wrong=check('.89','.89',['0.89'],A('-.001'))
    assert wrong[0] is False
    print(f'continuous [0.04,{top}], {len(slabs)} disjoint interiors; {len(keys)} anchor banks')
    print(f'primary {leaves} accepted leaves, {nodes} total nodes, excess strictly below -1e-9')
    print(f'independent polynomial check {sum(ind[l,r] for l,r,_ in slabs)} nodes, excess strictly negative')
    print(f'altered target -.001 at q=.89 rejected: {wrong}')
if __name__=='__main__':main(sys.argv[1],len(sys.argv)>2)
