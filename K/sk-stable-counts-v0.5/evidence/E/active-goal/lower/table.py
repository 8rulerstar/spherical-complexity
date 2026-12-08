"""Construct trials for moment-gated laws and their translated endpoints."""
import csv
from decimal import Decimal as D
from pathlib import Path
import sys
import numpy as np
P=Path(__file__).absolute().parent
sys.path.insert(0,str(P.parents[1]/'pair'))
from rescue import one,solve
# Each tuple is (right endpoint, lower support there). The translation starts at .74574.
families=[('.746','.00536'),('.747','.02694'),('.748','.04821'),('.749','.06919'),('.750','.08995'),
          ('.7502','.09408'),('.7504','.09820'),('.7505','.10026'),('.7506','.10232'),('.7507','.10438')]
def grid():
    coarse=[(2*k+1)/1000 for k in range(500)]
    return coarse+[.9993,.9995,.9997]
def jobs():
    for ee,bb in families:
        r,b=map(D,(ee,bb));v=2-2*r-D('.00001')
        left=max(D('.74574'),r-D('.001'))
        for e in (left,r):
            h=b+2*(e-r);slack=2-2*e-v
            assert h>0
            yield ee,('right' if e==r else 'left'),e,h,slack
def main():
    with (P/'trials.csv').open('w') as f:
        W=csv.writer(f);W.writerow(('family','side','e','b','slack','J','q','zp','zm','l','g'))
        for family,side,e,b,s in jobs():
            ef,bf,sf=map(float,(e,b,s))
            l,g,J,M=one(ef,bf,sf);x=np.array([ef,ef,l,g])
            for q in grid():
                x,_,err=solve(ef,bf,M,q,x);assert err<1e-6 and x[3]<0
                W.writerow((family,side,e,b,s,J,q,*[f'{u:.16g}' for u in x]))
            print(family,side,'e',e,'b',b,'positive J',J,flush=True);assert J>0
if __name__=='__main__':main()
