"""Energy bounds. Each restricted lower is drawn only on its certified domain."""
from pathlib import Path
import csv, math
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
ROOT=Path(__file__).absolute().parent
def load(path):
    with path.open() as fp:return list(csv.DictReader(fp))
def field(e):
    m,v=2*e,2-2*e
    def shape(t):
        s=math.exp(-t*t/2)/(math.sqrt(2*math.pi)*ndtr(t))
        return s,t+s,1-s*(t+s)
    t=brentq(lambda t:shape(t)[2]-v*(shape(t)[1]/m)**2,.8,3.1)
    s,u,_=shape(t)
    return math.log(2*ndtr(t))-math.log(u/m)+(1-t*s-v)/2-e*e
def main():
    curve=load(ROOT/'margin/curve.csv');curve=[r for r in curve if float(r['e'])<=.7632+1e-13]
    x=np.array([float(r['e']) for r in curve])
    a,u,ann=[np.array([float(r[k]) for r in curve]) for k in ('A_lower','hard_upper','annealed')]
    ec=x[0];eb=.74564467728126;end=.74574
    assert .6721329758<ec<.672132976 and x[-1]==.7632
    for row in load(ROOT/'field/field-rates.csv'):
        assert abs(field(float(row['energy']))-float(row['S_lo']))<2e-11
    segs=load(ROOT/'translated/segments.csv')
    rights={r['family']:float(r['J_lo']) for r in load(ROOT/'translated/certified-segments.csv') if r['side']=='right'}
    strengthened=.00325111431818
    def translated(e):
        values=[rights[s['family']]+float(s['e_right'])**2-e*e for s in segs if float(s['e_left'])<=e<=float(s['e_right'])]
        return max(values,default=float('nan'))
    def series(e):
        return (field(e) if ec<=e<=eb else float('nan'),
                field(e) if eb<=e<=end else float('nan'),
                translated(e),strengthened if e==.75 else float('nan'))
    cols=['e','A_lower','C_upper','annealed','B_lower','moment_lower','translated_lower','moment_margin_point','best_lower','width']
    depths=sorted(set([*x,ec,eb,end,.75,*[float(r[k]) for r in segs for k in ('e_left','e_right')]]))
    data=[]
    for e in depths:
        A,U,N=(np.interp(e,x,yy) for yy in (a,u,ann));gates=series(e)
        best=max([A]+[g for g in gates if np.isfinite(g)])
        assert best<=U+3e-12
        data.append([e,A,U,N,*gates,best,max(0,U-best)])
    with (ROOT/'plot-data.csv').open('w') as f:
        w=csv.writer(f);w.writerow(cols)
        w.writerows([[v if np.isfinite(v) else '' for v in row] for row in data])
    plt.rcParams.update({'font.size':9.5,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42})
    fig,(ax,gap)=plt.subplots(2,1,figsize=(7.1,5.6),sharex=True,gridspec_kw={'height_ratios':[2.3,1]})
    colC,colA,colB,colS='#285675','#69727c','#00765b','#ae4920'
    yu=lambda z:np.interp(z,x,u)
    # Break at every change of available family; no connecting segment through a missing domain.
    for left,right in zip([ec,end,.746,.747,.748,.749,.75],[end,.746,.747,.748,.749,.75,x[-1]]):
        z=np.linspace(left,right,220)
        if left==ec:bottom=np.array([field(i) for i in z])
        elif left>=.75:bottom=np.interp(z,x,a)
        else:
            idx=next(s for s in segs if float(s['e_right'])==right)
            bottom=rights[idx['family']]+right**2-z*z
        ax.fill_between(z,bottom,yu(z),color='#dce8ef',zorder=0)
        gap.fill_between(z,0,np.maximum(0,yu(z)-bottom),color='#dce8ef')
        gap.plot(z,np.maximum(0,yu(z)-bottom),color=colC,lw=1.4)
        if ec<left<.75:ax.plot(z,bottom,color=colS,lw=2)
    ax.plot(x,u,color=colC,lw=2,label='C upper')
    ax.plot(x,a,color=colA,ls='--',lw=1.5,label='A lower')
    z=np.linspace(ec,eb,320);ax.plot(z,[field(e) for e in z],color=colB,lw=2.4,label='B lower, mean and variance')
    z=np.linspace(eb,end,20);ax.plot(z,[field(e) for e in z],color=colS,lw=2.5,label='Strengthened lower')
    ax.scatter([.75],[strengthened],color=colS,s=23,zorder=5)
    gap.scatter([.75],[yu(.75)-strengthened],color=colS,s=18,zorder=5)
    # Reference curve requested with the underlying E study.
    tap=load(ROOT.parent/'C/replica/tap-curve.csv')
    q,j=zip(*sorted((float(r['depth']),float(r['Sigma_TAP'])) for r in tap))
    ax.plot(q,j,ls=':',color='#80688f',lw=1.3,label='Marginal TAP, approximate 1RSB')
    ax.plot(x,ann,ls=(0,(3,2,1,2)),color='#686057',lw=1.3,label='Unrestricted annealed')
    ax.set_ylabel('Log count per spin');gap.set_ylabel('Bound width')
    ax.legend(frameon=False,fontsize=8.2,loc='upper right');ax.set_ylim(-.005,.135);gap.set_ylim(bottom=0)
    gap.set_xlim(ec,.7632);gap.set_xlabel('Energy depth per spin');gap.yaxis.set_major_locator(MaxNLocator(4))
    for panel in (ax,gap):
        panel.grid(axis='y',lw=.45,alpha=.28)
        panel.axvline(eb,color='#83766b',lw=.65,ls=':',zorder=0)
    gap.annotate(r'$e_B$',(eb,0),xytext=(-6,6),textcoords='offset points',ha='right')
    fig.subplots_adjust(left=.13,right=.975,bottom=.105,top=.975,hspace=.14)
    fig.savefig(ROOT/'energy-bands.png',dpi=205)
    fig.savefig(ROOT/'paper-addendum/energy-bands.pdf')
    plt.close(fig)
if __name__=='__main__':main()
