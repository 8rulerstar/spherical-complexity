"""Find an actual finite-cell lower value of the same conditional-partner estimator."""
from pathlib import Path
import sys
here=Path(__file__).parent
sys.path.insert(0,str(here.parent/'second-tail'))
sys.argv=[sys.argv[0],str(here/'robust.json')]
import replay

w=[]
for f in (0.0025,0.003):
    for r in (.9,1.1,1.3,1.36,1.4,1.44,1.47):
        for t in (.03,.05,.07,.09,.11):
            both=replay.at((f,f,r,r,t,t))
            w.append((float(both[0]),f,r,t,float(both[1])))
x=max(w)
print('point enclosure',x)
assert x[0]>.0003 and x[-1]<.00258
