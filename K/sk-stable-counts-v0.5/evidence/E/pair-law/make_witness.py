"""[수치만] Supply symmetric integer cell masses for the separate exact checker."""
from transport import HERE, try_law, Q, E
import numpy as np
from pathlib import Path
import csv

n=128
den=200*n**2*10**9
block=np.array([183,17],dtype=np.int64)*n**2*10**9
raw=try_law(n,E,Q)[4]
mixture=1e-7
D=(1-mixture)*raw+mixture*(block/den)[:,None,None]/n**2
count=np.triu(np.floor(den*D).astype(np.int64))
for c in count:
    c+=np.triu(c,k=1).T.copy()
di=np.diag_indices(n)
count[1][di]+=den//n-count.sum(axis=(0,2))
delta=block[0]-count[0].sum()
index=np.argmax(count[1][di] if delta>=0 else count[0][di])
count[0,index,index]+=delta
count[1,index,index]-=delta
assert np.all(count>0) and np.all(count==count.transpose(0,2,1))
assert np.all(count.sum(axis=(1,2))==block) and np.all(count.sum(axis=(0,2))==den//n)
with (HERE/'cells.csv').open('w') as f:
    wr=csv.writer(f);wr.writerow(['i','j','agree','disagree'])
    for i in range(n):
        for j in range(i,n):
            wr.writerow([i,j,count[0,i,j],count[1,i,j]])
print('N',n,'denominator',den,'diagonal mass correction',int(delta),'row',int(index),'minimum',int(count.min()))
