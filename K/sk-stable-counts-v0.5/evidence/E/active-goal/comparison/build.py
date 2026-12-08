"""Rebuild directed point bounds and a numerical rendering between the certified depths."""
from pathlib import Path
from decimal import Decimal as D, getcontext
from collections import defaultdict
import csv
import importlib.util
import math
import re
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import ndtr
from scipy.optimize import brentq

P=Path(__file__).resolve().parent; E=P.parents[1]
sys.dont_write_bytecode=True
getcontext().prec=70
def module(key, path):
    s=importlib.util.spec_from_file_location(key,path); m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
sp=module('spec_bounds',P.parent/'spectral/verify.py')
rep=module('spec_trial',P.parent/'spectral/replay.py')
cm=module('cm_bounds',E/'margin/certify.py')
cg=module('cm_float',E/'margin/grid.py')
pt=sp.P
def rows(f):
    with f.open() as fp:return list(csv.DictReader(fp))
def tubes():
    bands=[]
    for src,title in [(E/'translated/certified-segments.csv','translated'),(P.parent/'lower/primary-bounds.csv','moment')]:
        families=defaultdict(list)
        for r in rows(src):families[r['family']].append((D(r['e']),D(r['J_lo']),r['side']))
        for name, ends in families.items():
            (l,jl,_),(r,jr,_)=sorted(ends)
            assert len(ends)==2 and l<r
            bands.append((l,r,max(jl+l*l,jr+r*r),title+' '+name))
    assert len(bands)==16
    strong=rows(P.parent/'strong-lower/segments.csv')
    assert {r['family'] for r in strong}>={'0','1','2','3','4'}
    for row in strong:
        l,r,jl,jr=(D(row[k]) for k in ('L','R','J_L_lo','J_R_lo'))
        assert l<r and all(int(row[k])>0 for k in ('primary_panels_L','primary_panels_R','replay_panels_L','replay_panels_R'))
        bands.append((l,r,max(jl+l*l,jr+r*r),'quartic '+row['family']))
    return bands
BANDS=tubes()
THERM={int(r['beta']):D(r['trial_pressure_hi']) for r in rows(P.parent/'endpoint/pressure.csv')}
assert len(THERM)==15
audit=(P.parent/'strong-lower-audit/check.log').read_text()
audit_center,audit_radius=map(D,re.search(r'J \[([.0-9]+) \+/- ([0-9.e+-]+)\]',audit).groups())
audit_j_lo=audit_center-audit_radius
assert D('.01029223657')<audit_j_lo<audit_center+audit_radius<D('.01029223659')
band_upper={}
for depth,logfile,delta,count in [('.74','upper74.log','.00013',23216),('.75','upper250.log','.00025',123618)]:
    log=(P.parent/'band-upper'/logfile).read_text()
    center,radius=map(D,re.search(r'fixed-depth [0-9.]+ upper \[([0-9.]+) \+/- ([0-9.e+-]+)\]',log).groups())
    assert f'leaves {count} nodes {2*count-1}' in log and 'FAIL' in log
    base=D(next(r['functional_hi'] for r in rows(P.parent/'spectral/bounds.csv') if D(r['energy'])==D(depth)))
    assert center-radius<=base-D(delta)<=center+radius
    band_upper[D(depth)]=base-D(delta)
deep_log=(P.parent/'deep-lower/single.log').read_text()
jj,jr=map(D,re.search(r'J=\[([.0-9]+) \+/- ([0-9.e+-]+)\]',deep_log).groups())
deep_lo,deep_hi=jj-jr,jj+jr
assert D('.00148055824752')<deep_lo<deep_hi<D('.00148055824768')
BANDS.append((D('.7528'),D('.755'),deep_lo+D('.755')**2,'quartic and Rayleigh gate'))
jlog=(P.parent/'deeper-gate/p757/single.log').read_text()
jj7,jr7=map(D,re.search(r'J=\[([.0-9]+) \+/- ([0-9.e+-]+)\]',jlog).groups())
j7lo,j7hi=jj7-jr7,jj7+jr7
assert D('.00110389831190')<j7lo<j7hi<D('.00110389831210')
BANDS.append((D('.755'),D('.757'),j7lo+D('.757')**2,'second quartic and Rayleigh gate'))
eighth=P.parent/'deeper-gate/polynomial'
j8,rad8=map(D,re.search(r'J \[([.0-9]+) \+/- ([0-9.e+-]+)\]',(eighth/'single.log').read_text()).groups())
j8lo,j8hi=j8-rad8,j8+rad8
assert D('.00167852327')<j8lo<j8hi<D('.00167852329')
assert '120 slabs, 256266 leaves, 512412 nodes' in (eighth/'ledger.log').read_text()
assert 'complete 24 slabs, leaves 8487' in (P.parent/'band-sectors/uniform.log').read_text()
assert (P.parent/'second-tail/translation.log').is_file()
BANDS.append((D('.757'),D('.7578'),j8lo+D('.7578')**2,'sextic field and Rayleigh gate'))
shape=P.parent/'e758-frame/shape-proof'
j9,rad9=map(D,re.search(r'J \[([.0-9]+) \+/- ([0-9.e+-]+)\]',(shape/'single.log').read_text()).groups())
j9lo,j9hi=j9-rad9,j9+rad9
assert D('.002603888666')<j9lo<j9hi<D('.002603888674')
assert '109 slabs, 167550 leaves, 334991 nodes' in (shape/'ledger.log').read_text()
assert '109 slabs 747943 nodes pending []' in (shape/'independent-ledger.log').read_text()
assert '109 slabs 339575 nodes pending []' in (shape/'translated-ledger.log').read_text()
assert '109 slabs 747961 nodes pending []' in (shape/'translated-independent-ledger.log').read_text()
assert '380' in (P.parent/'e758-robust-center/translated.log').read_text()
assert '0.251139547160806' in (P.parent/'second-tail/bond-translation.log').read_text()
upward=shape.parent/'upward'
assert '112 slabs 422352 nodes' in (upward/'pinned-primary.log').read_text()
assert '112 slabs 910762 nodes' in (upward/'pinned-independent.log').read_text()
assert (upward/'pinned-inputs.sha256').is_file()
assert 'Leaves 3213' in (P.parent/'second-tail/gate-replay758-tight.log').read_text()
assert '629' in (P.parent/'e758-robust-center/cauchy-up.log').read_text()
BANDS.append((D('.7578'),D('.75805'),j9lo+D('.758')**2,'translated degree-six law and two residual gates'))
glog=(P.parent/'ground-ceiling/cert22.log').read_text().splitlines()[0].split('interval')[1]
gcenter,grad=map(D,re.findall(r'\[([.0-9]+) \+/- ([0-9.e+-]+)\]',glog)[-1])
GROUND_HI=gcenter+grad
assert GROUND_HI<D('.763168003')
fourier=(P.parent/'ground-lower/ground-fourier-22.log').read_text()
ft_up=D(re.search(r'levels 22 denominator [0-9]+ trial [0-9.]+ ([0-9.]+)',fourier)[1])
# The verifier prints an outward float representation. Enlarge one further decimal ulp.
GROUND_HI=min(GROUND_HI,ft_up+D('1e-15'))
assert GROUND_HI<D('.763167019')
slog=(P.parent/'terminal-entropy/bounds.log').read_text()
sm,sr=map(D,re.search(r'beta-squared entropy lower \[[^\]]+\] upper \[([0-9.]+) \+/- ([0-9.e+-]+)\]',slog).groups())
SHELL_THERM_UP=sm+sr
assert D('.79370438378')<SHELL_THERM_UP<D('.793704383781')
def shell_upper(e):
    if e>=GROUND_HI:return D(0)
    # Directed cube root of [3(P_hi-e)/2]^2 using a rational cube test.
    rhs=SHELL_THERM_UP*(D('1.5')*(GROUND_HI-e))**2
    unit=D(10)**24
    k=int((rhs**(D(1)/3))*unit)+2
    assert (D(k)/unit)**3>rhs
    return D(k)/unit
extra_pressure={}
for rr in rows(P.parent/'ground-lower/point-bounds.csv'):
    e,b,up=map(D,(rr['e'],rr['beta'],rr['trial_hi']))
    extra_pressure[b]=min(extra_pressure.get(b,D(100)),up+b*e)
THERM.update(extra_pressure)
neighbor_dir=P.parent/'energy-neighbors'
stable_upper={D(rr['energy']):D(rr['certified_upper']) for rr in rows(neighbor_dir/'bounds.csv')}
budget={D(rr['energy']):D(rr['beta']) for rr in rows(neighbor_dir/'bounds.csv')}
assert set(stable_upper)==set(map(D,['.760','.762','.763']))
for logfile in ('thermal-refine.log','deep-thermal.log'):
    for line in (neighbor_dir/logfile).read_text().splitlines():
        fields=line.split()
        e,beta=D(fields[0]),budget[D(fields[0])]
        pressure=D(fields[-1])+D('1e-15')+beta*e
        THERM[beta]=min(THERM.get(beta,D(1000)),pressure)
tree_dir=P.parent/'replica-neighbors'
decoder=(tree_dir/'decoder.log').read_text()
for line in decoder.splitlines():
    if 'stable upper [' not in line:
        continue
    e=D(line.split()[0])
    beta={D('.760'):D('5.30544'), D('.762'):D('7.41726')}[e]
    thermal_up=D(re.search(r'thermal upper (\.[0-9]+)',line)[1])
    THERM[beta]=min(THERM.get(beta,D(1000)),thermal_up+beta*e)
    mid,rad=map(D,re.search(r'stable upper \[([0-9.]+) \+/- ([0-9.e+-]+)\]',line).groups())
    stable_upper[e]=min(stable_upper[e],mid+rad)
tree=(tree_dir/'sharp-tree.log').read_text()
mid,rad=map(D,re.search(r'overall \[([0-9.]+) \+/- ([0-9.e+-]+)\]',tree).groups())
assert 'rejects a .0252355' in tree and D('.02523599244')<mid-rad<mid+rad<D('.025235992444')
stable_upper[D('.760')]=min(stable_upper[D('.760')],mid+rad)
refined=(tree_dir/'refined-decoder.log').read_text()
cert_ball=r'\[([0-9.]+) \+/- ([0-9.e+-]+)\]'
def outward(ball):
    mid,rad=map(D,ball)
    return mid+rad
for line in refined.splitlines():
    if ' thermal [' in line:
        e=D(line.split()[0]);beta={D('.760'):D('5.30596'),D('.762'):D('7.42227'),D('.763'):D('14.22215')}[e]
        pressure,endpoint=[outward(v) for v in re.findall(cert_ball,line)[1:3]]
        THERM[beta]=min(THERM.get(beta,D(1000)),pressure+beta*e)
        stable_upper[e]=min(stable_upper[e],endpoint)
    if 'same tree, longer path' in line:
        stable_upper[D('.760')]=min(stable_upper[D('.760')],outward(re.search('overall '+cert_ball,line).groups()))
assert stable_upper[D('.760')]<D('.025233671680') and stable_upper[D('.763')]<D('.003560241863') and stable_upper[D('.762')]<D('.013000876316')
band_extension=(P.parent/'band-sectors/extension.log').read_text()
assert '16 slabs 3094 leaves' in band_extension and 'shifted .0006 fails' in band_extension
def cap(e):
    m=2*pt(e);v=2-m
    def f(x):
        u,V,_=sp.free(x);return v*u.square()-m.square()*V
    t=sp.root_increasing(f,'1','2.3')
    u=sp.free(t)[0]; beta=u/m
    return sp.raw_rate(m,t*beta,beta.square(),v)
def thermal(e):
    return min((p-b*e,b) for b,p in THERM.items())
def make():
    tc=sp.root_increasing(lambda t:sum(sp.free(t)[:2])-2,'1','1.2')
    m,_,r=sp.free(tc);ec=m/2
    j=(2*sp._normal_cdf(tc)).ln()+r.square()/2-ec.square()
    out=[dict(depth='e_c',e_lo=ec.lower,e_hi=ec.upper,lower=j.lower,upper=j.upper,width_upper=D(0),positive='yes',lower_source='critical theorem',upper_source='critical theorem',spectral_upper=j.upper,C_upper='',thermal_upper='',beta='',dual_u='',dual_linear='')]
    requested='.673 .68 .69 .70 .72 .74 .74564 .74574 .746 .747 .748 .749 .750 .7501 .7502 .7503 .7504 .7505 .7506 .7507 .753 .754 .755 .756 .757 .758 .76 .762 .763 .76316 .763166 .76317 .7632'.split()
    energy=sorted(set(map(D,requested))|{x for b in BANDS for x in b[:2]})
    for e in energy:
        u,p,y=rep.optimize(float(e))
        rec=dict(energy=str(e),u=f'{u:.14f}',linear=f'{p:.14f}',upper=f'{y:.15f}')
        ang=sp.check_row(rec)[0].upper
        trial=cg.row(float(e))
        scal=cm.row(str(e),f'{trial[4]:.10f}',f'{trial[6]:.10f}')
        C=D(scal[12]); A=D(scal[7])
        T,b=thermal(e)
        upper,source=min((ang,'angular'),(C,'older C'),(T,'thermal'))
        upper,source=min((upper,source),(shell_upper(e),'Parisi endpoint'))
        lower,cert=max((D(0),'trivial'),(A,'positive margin') if A>0 else (D(0),'trivial'))
        if e<=D('.74574'):
            base=cap(e).lower
            lower,cert=max((lower,cert),(base,'moment gate' if e>D('.74564467728126') else 'variance gate'))
        if e==D('.75'):
            lower,cert=max((lower,cert),(audit_j_lo,'quartic point audit'))
        if D('.755')<=e<=D('.760'):
            upper,source=min((upper,source),(ang-D('.00018'),'uniform upper spectral band'))
        if e in stable_upper:
            upper,source=min((upper,source),(stable_upper[e],'weak-field entropy'))
        if e in band_upper:
            upper,source=min((upper,source),(band_upper[e],'shared upper spectral band'))
        for lo,hi,intercept,label in BANDS:
            if lo<=e<=hi:lower,cert=max((lower,cert),(intercept-e*e,label))
        assert 0<=lower<=upper and upper<=min(ang,C,T)
        assert (upper==0)==(e>=GROUND_HI)
        out.append(dict(depth=e,e_lo=e,e_hi=e,lower=lower,upper=upper,width_upper=upper-lower,positive='yes' if lower>0 else ('no' if upper==0 else 'unproved'),lower_source=cert,upper_source=source,spectral_upper=ang,C_upper=C,thermal_upper=T,beta=b,dual_u=rec['u'],dual_linear=rec['linear']))
    with (P/'table.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    return out

def mills(t):
    r=math.exp(-t*t/2)/math.sqrt(2*math.pi)/ndtr(t)
    return t+r,1-r*(t+r),r
def fp_angular(e):
    m=2*e;k=2-m
    def spatial(u):
        a=1+u*u/((1+u)*k)
        t=brentq(lambda t:mills(t)[0]-m*math.sqrt(a),0,3)
        return a,t,mills(t)[1]/a
    if spatial(0)[2]<=k:u=0
    else:u=brentq(lambda u:spatial(u)[2]-k*(1+u),0,.995)
    a,t,v=spatial(u);p=t*math.sqrt(a)
    return math.log(2*ndtr(t))-.5*math.log(a)+t*t/2+m*m/4-p*m-(1-a)*(m*m+v)/2-(math.log1p(u)-u+u*u/2)/2
def fp_cap(e):
    m=2*e;v=2-m
    t=brentq(lambda t:mills(t)[1]*m*m-v*mills(t)[0]**2,1,2.3)
    u,_,r=mills(t);beta=u/m
    return math.log(2*ndtr(t)/beta)+(1-t*r-v)/2-e*e

def draw(out):
    ec=float(out[0]['e_lo']);end=.7632
    cuts=sorted({ec,.74574,end,.75,.758,.760,*[float(x) for b in BANDS for x in b[:2] if ec<float(x)<end]})
    old=rows(E/'margin/curve.csv')
    cx=[float(z['e']) for z in old];cy=[float(z['hard_upper']) for z in old]
    fig,ax=plt.subplots(2,1,figsize=(8.0,7.0),sharex=True,gridspec_kw={'height_ratios':[2.25,1]})
    colors=('#154762','#176e55','#a25725'); marked=[False]*3
    for left,right in zip(cuts,cuts[1:]):
        xs=np.linspace(left,right,max(5,int(450*(right-left)/(end-ec))))
        mid=(left+right)/2
        active=[b for b in BANDS if float(b[0])<mid<float(b[1])]
        ys=[];us=[]
        for e in xs:
            low=max([0.]+([fp_cap(e)] if mid<=.74574 else [])+[float(z[2])-e*e for z in active])
            high=min(float(SHELL_THERM_UP)**(1/3)*(1.5*max(0,float(GROUND_HI)-e))**(2/3),fp_angular(e)-(.00018 if .755<=mid<=.760 else 0),np.interp(e,cx,cy),*(float(y)-float(b)*e for b,y in THERM.items()))
            ys.append(low);us.append(high)
        lab='Lower constructions' if not marked[0] else None
        ax[0].plot(xs,ys,c=colors[1],lw=1.7,label=lab)
        ax[0].plot(xs,us,c=colors[0],lw=1.7,label='Upper constructions' if not marked[0] else None)
        ax[0].fill_between(xs,ys,us,color='#c5dfe5',alpha=.50)
        ax[1].plot(xs,np.array(us)-ys,c=colors[2],lw=1.6)
        marked[0]=True
    x=[float(r['e_lo']) for r in out]
    ax[0].scatter(x,[float(r['upper']) for r in out],s=13,c=colors[0],zorder=4,label='Certified table depths')
    ax[0].scatter(x,[float(r['lower']) for r in out],s=11,c=colors[1],zorder=4)
    ax[1].scatter(x,[float(r['width_upper']) for r in out],s=11,c=colors[2],zorder=4)
    x75=float(D('.75'));ip=next(i for i,r in enumerate(out) if r['depth']==D('.75'))
    ax[0].scatter([x75],[float(out[ip]['lower'])],s=45,facecolors='none',edgecolors=colors[1],lw=1.1,zorder=5,label='Additional point check at .75')
    ax[0].set_title('Energy-resolved bounds for one-flip stable SK states',loc='left',fontsize=14)
    ax[0].set_ylabel('Log count per spin');ax[1].set_ylabel('Upper minus lower');ax[1].set_xlabel('Energy depth per spin')
    ax[0].legend(frameon=False,fontsize=8)
    for a in ax:
        a.set_ylim(bottom=-.0015);a.grid(axis='y',lw=.4,alpha=.4)
        a.spines[['top','right']].set_visible(False)
    ax[1].set_xlim(ec-.0005,end+.0005)
    fig.text(.115,.022,'Dots show certified bounds. Lines evaluate the constructions numerically between table depths.',fontsize=8)
    fig.subplots_adjust(left=.115,bottom=.11,top=.935,right=.98,hspace=.14)
    fig.savefig(P/'figure.png',dpi=180)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions.')
    data=make()
    assert any(r['depth']==D('.7507') and r['lower']>D('.00011762') for r in data)
    assert data[0]['width_upper']==0
    assert next(r for r in data if r['depth']==D('.76317'))['upper']<D('.006814')
    old_band_sources=(E/'translated/certified-segments.csv',P.parent/'lower/primary-bounds.csv')
    upper_intercepts=[]
    for row in rows(P.parent/'strong-lower/segments.csv'):
        l,r,jl,jr=(D(row[k]) for k in ('L','R','J_L_hi','J_R_hi'))
        upper_intercepts.append((l,r,min(jl+l*l,jr+r*r)))
    for src in old_band_sources:
        f=defaultdict(list)
        for row in rows(src):f[row['family']].append((D(row['e']),D(row['J_hi'])))
        for pts in f.values():
            (l,jl),(r,jr)=sorted(pts)
            upper_intercepts.append((l,r,min(jl+l*l,jr+r*r)))
    upper_intercepts.extend([(D('.7528'),D('.755'),deep_hi+D('.755')**2),(D('.755'),D('.757'),j7hi+D('.757')**2),(D('.757'),D('.7578'),j8hi+D('.7578')**2),(D('.7578'),D('.75805'),j9hi+D('.758')**2)])
    for e,good,bad in [('.75','.01029223657','.01029223660'),('.7507','.00698','.00699'),('.7522','.00369637115','.00369637118'),('.7526','.00168578066','.00168578069'),('.7528','.00479771824','.00479771826'),('.755','.00412789831','.00412789832'),('.757','.00289036327','.00289036329'),('.7578','.00290704866','.00290704868'),('.758','.002603888666','.002603888674'),('.75805','.002528086166','.002528086174')]:
        v=D(e)
        ub=max([h-v*v for l,r,h in upper_intercepts if l<=v<=r]+([audit_center+audit_radius] if v==D('.75') else []))
        value=next(r for r in data if r['depth']==v)['lower']
        assert D(good)<value<=ub<D(bad),(e,value,ub)
    assert all(next(r for r in data if r['depth']==e)['upper']==v for e,v in band_upper.items())
    assert all(next(r for r in data if r['depth']==e)['upper']==v for e,v in stable_upper.items())
    draw(data)
    print(len(data),'rows',sum(r['positive']=='yes' for r in data),'positive lower bounds')
