"""Plot certified discrete bounds as bars and physical saddles as curves."""
from pathlib import Path
import csv
import os
from tempfile import TemporaryDirectory
from decimal import Decimal as D

root=Path(__file__).resolve().parent.parent
cache=TemporaryDirectory(dir=root/'figures')
os.environ['MPLCONFIGDIR']=cache.name
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))
def key(x):
    return round(float(x),10)
bounds=read(root/'bounds/plot-bounds.csv')
rs=read(root/'bray/rs-curve.csv')
dcl=read(root/'dcl/finite-curve.csv')
annrows=read(root.parent/'F/numbers/bounds.csv')
curve=read(root.parent/'C/replica/tap-curve.csv')
ec=float(bounds[0]['e'])
sc=float(bounds[0]['upper'])
rpoints={key(r['e']):float(r['sigma_RS_hardspin']) for r in rs}
fpoints={key(r['depth']):float(r['sigma']) for r in dcl}
# Independently enclosed saddle centres from the two fixed-depth tests.
assert '0.015169939' in (root/'bounds/rs.log').read_text()
assert '0.007737338' in (root/'bounds/sub.log').read_text()
rpoints[.763]=.01516993916476
fpoints[.763]=.0077373384395
rpoints[key(ec)]=fpoints[key(ec)]=sc
out=[]
for row in bounds:
    e=key(row['e']);lo,hi=D(row['lower']),D(row['upper'])
    def classify(value):
        if value is None:
            return ''
        return 'above' if D(str(value))>hi else 'below' if D(str(value))<lo else 'inside'
    r,f=rpoints.get(e),fpoints.get(e)
    if e==key(ec):
        # Both saddles use the exact same critical limit. Never compare a
        # float-rounded ordinate to a 25-place directed enclosure.
        centre=(lo+hi)/2
        out.append([row['e'],lo,hi,centre,'same critical limit',centre,'same critical limit'])
    else:
        out.append([row['e'],lo,hi,r,classify(r),f,classify(f)])
    if e in (.675,.68,.69,.70,.72):
        assert classify(r)==classify(f)=='inside'
    if e==.763:
        assert classify(r)==classify(f)=='above'
with (root/'comparison-points.csv').open('w') as file:
    writer=csv.writer(file)
    writer.writerow(['depth','discrete_lower','discrete_upper','correlated_RS','RS_vs_bracket_numerical','two_group_1RSB','one_step_vs_bracket_numerical'])
    writer.writerows(out)

style={'rs':'#245c9b','rb':'#bd4d23','bound':'#206958','ann':'#687481'}
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':'#16242b','axes.titleweight':'bold','pdf.fonttype':42})
fig,(ax,az)=plt.subplots(1,2,figsize=(10.9,4.8),gridspec_kw={'width_ratios':[1.46,1]})
bb=np.array([[float(r['e']),float(r['lower']),float(r['upper'])] for r in bounds])
rxy=np.array(sorted(rpoints.items()))
dense={float(r['depth']):float(r['Sigma_TAP']) for r in curve}
dense.update(fpoints)
fxy=np.array(sorted(dense.items()))
anneal={key(r['e']):float(r['Sigma_annealed']) for r in rs}
for row in annrows:
    assert abs(anneal[key(row['e'])]-float(row['Sigma_lo']))<4e-15
anneal[ec]=sc
axy=np.array(sorted(anneal.items()))
for aa in (ax,az):
    aa.grid(axis='y',color='#e5e8e8',linewidth=.65)
    aa.set_axisbelow(True)
    aa.axhline(0,color='#626568',linewidth=.75)
    aa.vlines(bb[:,0],bb[:,1],bb[:,2],color=style['bound'],alpha=.44,linewidth=.9)
    aa.scatter(bb[:,0],bb[:,1],s=20,c=style['bound'],marker='_',zorder=5)
    aa.scatter(bb[:,0],bb[:,2],s=20,c=style['bound'],marker='_',zorder=5)
    aa.plot(axy[:,0],axy[:,1],color=style['ann'],ls=':',lw=1.65)
    aa.plot(rxy[:,0],rxy[:,1],color=style['rs'],ls='--',lw=1.7)
    aa.plot(fxy[:,0],fxy[:,1],color=style['rb'],lw=2)
    aa.set_xlabel('Energy depth  $e$')
ax.set(xlim=(.670,.7665),ylim=(-.002,.13),ylabel='Complexity per spin   (natural log)')
ax.set_title('From the transition to the ground state',loc='left',fontsize=12)
ax.annotate('$e_c$',(ec,sc),xytext=(.675,.127),color='#343c45',fontsize=10)
az.set_title('The same saddles near the ground state',loc='left',fontsize=12)
az.set(xlim=(.760,.7655),ylim=(-.00075,.024))
az.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
upperP=.763167018134
xx=np.linspace(.760,upperP,400)
edge_line,=az.plot(xx,(1.5*(upperP-xx))**(2/3),color=style['bound'],lw=1.1,alpha=.9,label='Continuous upper bound')
az.plot([upperP,.7655],[0,0],color=style['bound'],lw=2.5)
ground=az.axvspan(.76307316,upperP,color='#757575',alpha=.16,linewidth=0,label='Ground-depth enclosure')
az.legend(handles=[edge_line,ground],loc='upper right',frameon=False,fontsize=8.3)
az.scatter([.763,.763],[rpoints[.763],fpoints[.763]],marker='o',s=30,c=[style['rs'],style['rb']],zorder=6)
az.scatter([.763],[.003560241862917809],color=style['bound'],marker='D',s=21,zorder=6)
az.annotate('at $e=.763$',(.763,.0077373384),xytext=(.7635,.0098),fontsize=9,
            arrowprops={'arrowstyle':'-','color':'#545454','linewidth':.7})
legend=[Line2D([],[],color=style['ann'],ls=':',label='Annealed'),
        Line2D([],[],color=style['rs'],ls='--',label='Correlated RS (physics)'),
        Line2D([],[],color=style['rb'],label='Two-group 1RSB (physics)'),
        Line2D([],[],color=style['bound'],marker='|',markersize=12,ls='none',label='Discrete bounds at tested depths')]
fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.01),ncol=4,frameon=False,fontsize=9.3)
fig.subplots_adjust(left=.078,right=.988,bottom=.23,top=.925,wspace=.18)
for ext in ('pdf','png'):
    meta={'CreationDate':None,'ModDate':None} if ext=='pdf' else {}
    fig.savefig(root/'figures'/f'physics-vs-discrete.{ext}',dpi=210,bbox_inches='tight',metadata=meta)
plt.close(fig)
cache.cleanup()
print('matched point table',len(out),'levels; five F depths inside; two certified solutions exceed the .763 upper')
