"""[수치만] Direct equation, Table I, Table II, and native Fig. 2 comparison."""
import csv, os, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from math import exp,log,pi
from scipy.special import log_ndtr
from scipy.optimize import brentq
from tap import ROOT
sys.dont_write_bytecode=True
with (ROOT/'table-check.csv').open() as f:
    end=list(csv.DictReader(f))[-1]
def mills(t):return exp(-t*t/2-log(2*pi)/2-log_ndtr(t))
def energy(t):return (t+mills(t))/2
def rate(t):return log(2)+log_ndtr(t)+mills(t)**2/2-energy(t)**2
e0=energy(brentq(rate,1.,2.,xtol=5e-15))
rows=[('I','annealed depth at zero',.79067,e0),
      ('I','two-group 1RSB depth at zero',.76520,float(end['depth_at_zero'])),
      ('I','Parisi depth, external reference',.76317,None),
      ('II','two-group 1RSB depth at zero',.765203540763,float(end['depth_at_zero'])),
      ('II','replica parameter y at zero',4.01330096717,float(end['y_at_sigma_zero'])),
      ('II','overlap difference 1-q at zero',.1247234066,1.-float(end['q']))]
with (ROOT/'published-rows.csv').open('w') as f:
    c=csv.writer(f);c.writerow(['table','observable','reported','computed','abs_difference'])
    for tab,obs,v,u in rows:c.writerow([tab,obs,v,u,abs(v-u) if u is not None else None])
with TemporaryDirectory(dir=ROOT,prefix='plot-cache-') as scratch:
    os.environ['MPLCONFIGDIR']=scratch;os.environ['XDG_CACHE_HOME']=scratch
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with (ROOT/'tap-curve.csv').open() as f:curve=list(csv.DictReader(f))
    with (ROOT/'figure2-check.csv').open() as f:vec=list(csv.DictReader(f))
    fig,ax=plt.subplots(1,2,figsize=(8.8,3.6),gridspec_kw={'width_ratios':[1.62,1]},layout='constrained')
    for axis in ax:
        axis.axvspan(.76317,.766,color='#e8e7e0')
        axis.plot([float(r['depth']) for r in curve],[float(r['Sigma_TAP']) for r in curve],color='#274a83',lw=1.8,label='Stationary equations')
        axis.plot([float(r['figure_depth']) for r in vec],[float(r['figure_complexity']) for r in vec],color='#ae6457',marker='.',lw=0,ms=2.3,label='Fig. 2 vector vertices')
        axis.spines[['top','right']].set_visible(False)
        axis.set_xlabel('Energy depth $e=-f$')
        axis.axhline(0,lw=.6,color='#5e5e5e')
        axis.axvline(.76317,color='#6f6958',ls='--',lw=1)
    ax[0].set_xlim(.671,.766)
    ax[0].set_ylim(-.003,.13)
    ax[0].set_ylabel('Two-group TAP complexity')
    ax[0].legend(frameon=False,fontsize=8)
    ax[1].set_xlim(.7615,.76545)
    ax[1].set_ylim(-.0005,.013)
    ax[1].text(.76324,.0114,'Parisi depth\n0.76317',color='#5b5546',fontsize=8)
    fig.savefig(ROOT/'tap-comparison.png',dpi=192)
    plt.close(fig)
print('T=0',rows)
