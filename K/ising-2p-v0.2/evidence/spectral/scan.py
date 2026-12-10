# (i) sign pattern of D(e) on a grid, (ii) unimodality of the annealed profile F(hb) on a grid. [Num]
import sys; sys.path.insert(0,'.')
from mixspec import *
for (c,p) in [(0.999,3),(0.9,3),(0.8,3),(0.9,4),(0.8,6),(0.6,6)]:
    m=Mix(c,p); es=np.linspace(0.45,0.85,41); Ds=[m.D(e)[0] for e in es]
    ch=[es[i] for i in range(40) if np.sign(Ds[i])!=np.sign(Ds[i+1])]
    mono=all(Ds[i+1]>Ds[i] for i in range(40))
    bad=0
    for e in (0.6,0.7,0.8):
        hbs=np.linspace(0.2,1.99,180); F=[m.Qp(h,m.r_of(e,h))-m.K0(h,m.r_of(e,h))[0] for h in hbs]
        d=np.sign(np.diff(F)); bad+=int(np.sum(d[1:]!=d[:-1])>1)
    print('c=%g p=%d sign changes of D near %s, D increasing on grid: %s, non-unimodal profiles: %d/3'%(c,p,['%.2f'%x for x in ch],mono,bad),flush=True)
