"""Cross-check and locate the remaining competitors of the six-moment .758 candidate."""
import re, numpy as np
from pathlib import Path
from higher import evaluate as six
from higher8 import evaluate as eight
def read(e):
    text=Path(__file__).with_name('critical-six.log').read_text()
    s=re.search(r'six '+str(e)+r' \d+ True \[(.*?)\] ([^ ]+)',text).groups()
    p=list(map(float,re.findall(r'float64\(([^)]+)\)',s[0])))
    return p,float(s[1])
if __name__=='__main__':
    for src_e in (.7577,.758):
        p,old=read(src_e)
        for e in (.7577,.7578,.758):
            b,v,c3,c4,ep,c5,c6=p
            for lev,f in ((6,six),(8,eight)):
                a=1-v/(2-2*e)-max(ep,.0003)
                qs=np.r_[np.linspace(.1,.97,55),.975,.98,.985]
                J,s=f(e,b,v,c3,c4,a,qs,shape5=c5,shape6=c6)
                r=np.array([v[0] for v in s])
                ix=np.nanargmax(r)
                print(src_e,e,lev,J,qs[ix],r[ix],np.count_nonzero(np.isnan(r)),flush=True)
