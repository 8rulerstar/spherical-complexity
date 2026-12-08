"""Plot only intervals with quantitative parameter endpoints; each vertical stroke is one integer p."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

root=Path(__file__).resolve().parent
with (root/'certified-ranges.csv').open() as f:rows=list(csv.DictReader(f))
p=np.array([int(r['p']) for r in rows])
lo=np.array([float(r['u_left']) for r in rows]);hi=np.array([float(r['u_right']) for r in rows])
assert np.array_equal(p,np.arange(4,101)) and all(lo==.5)
def star(n):
    def t(w):return .5*np.log1p(w)-(2*w+3*w*w+2*w**3/n)/(4*(1+w)**2)
    return n/(n+2*brentq(t,n-3.,1000.))
fig,ax=plt.subplots(figsize=(8.2,4.6))
fig.subplots_adjust(bottom=.27,left=.1,right=.98,top=.97)
stars=np.array([star(n) for n in p])
ax.vlines(p,stars,p/(p+2*hi),color='#84bcb6',linewidth=1.65,label='Cubic matching, positive interval of unspecified width')
ax.vlines(p,p/(p+2*hi),p/(p+2*lo),color='#08756a',linewidth=1.65,label='Cubic matching, explicit maxima interval')
ax.vlines(p[:8],p[:8]/(p[:8]+1),1,color='#84bcb6',linewidth=1.65)
ax.scatter(p,stars,color='#673f73',s=5,marker='.',label='Ground-depth boundary (numerical location)',zorder=3)
ax.scatter([24],[1200/1201],s=47,marker='x',c='#ad3d29',linewidths=1.8,label='Fixed-spectrum pair obstruction',zorder=4)
ax.set(xlim=(2,102),ylim=(0,1.035),xlabel='Interaction degree p',ylabel='Quadratic weight c')
ax.set_xticks([4,12,24,40,60,80,100]);ax.spines[['top','right']].set_visible(False)
fig.legend(*ax.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.018),ncol=2,frameon=False,fontsize=8)
fig.savefig(root/'parameter-map.png',dpi=165,bbox_inches='tight',pad_inches=.12)
