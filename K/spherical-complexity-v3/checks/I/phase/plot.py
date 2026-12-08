"""Discrete-p phase diagram. Colors refer to the all-critical Schur test."""
from pathlib import Path
import csv, os, tempfile
root=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(dir=root) as cache:
    os.environ['MPLCONFIGDIR']=cache
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    fig,ax=plt.subplots(figsize=(8.4,5.8),layout='constrained')
    marks=[]; colors=['#e1e4e7','#f4b879','#508cb5']
    def band(p,a,b,color):
        ax.barh(p,b-a,left=a,height=.96,color=color,edgecolor='none')
    band(3,0,1,colors[0])
    for row in csv.DictReader((root/'boundaries.tsv').read_text().splitlines(),delimiter='\t'):
        p=int(row['p'])
        if p>30:break
        c=float(row['critical_c_arb'].split()[0][1:]); bulk=p/(3*p-6)
        band(p,0,c,colors[0]);band(p,c,bulk,colors[1]);band(p,bulk,1,colors[2])
        marks.append((p,p**2*(p-1)/((p-2)*(p*p+p+6))))
    ax.plot([x for p,x in marks],[p for p,x in marks],color='#172c3b',marker='.',ms=3,lw=1.2)
    ax.set(xlim=(0,1),ylim=(2.45,30.55),yticks=[3,4,6,10,15,20,25,30],
           xlabel='Quadratic weight c',ylabel='Interaction degree p',
           title='Spherical 2+p mixtures: all-critical-point spectral separation')
    labels=['No onset below the ground depth','Subground onset, outside the Hessian bulk',
            'Subground onset, inside the Hessian bulk']
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,labels)]
                +[Line2D([],[],color='#172c3b',label='1-FRSB to FRSB ground-state boundary')],
                loc='outside lower center',ncol=2,fontsize=8.5,frameon=False)
    fig.savefig(root/'map.png',dpi=175)
