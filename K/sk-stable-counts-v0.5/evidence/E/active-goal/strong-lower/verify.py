"""Directed noncentral exact-quartic tests and quadratic/central outer cover."""
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from fractions import Fraction as F
from bisect import bisect_left
import csv,math,sys,argparse
P=Path(__file__).absolute().parent; E=P.parents[1]
def load(name,path):
    s=spec_from_file_location(name,path);m=module_from_spec(s);s.loader.exec_module(m);return m
# 'verify' is used upstream as an unqualified module. Make its own search path take precedence.
sys.path.insert(0,str(E/'lower/exact'))
ck=load('lower_cover',P.parent/'lower/check.py')
from enclosure import A,approx
base,rat,cv,f,pc=ck.base,ck.rat,ck.cv,ck.f,ck.pc

def run(btxt,mode):
    rows=list(csv.DictReader((P/('trials-'+btxt+'.csv')).open()))
    assert len(rows)==503 and mode in ('primary','replay')
    ind=mode=='replay'
    if ind:
        rc=load('other_moments',E/'refinements/recheck.py')
        rb=load('other_single',E/'translated/recheck.py');f.ctx.prec=154;f.ctx.cap=10
    else:f.ctx.prec=138;f.ctx.cap=7
    e,b,v=A('.75'),A(btxt),A('.49999')
    pc.positive.b=b;cv.calc_row=base.calc_row=pc.positive.row
    if ind:
        l,g,J=rb.one(e,b,v);prm=2*e,v,v+4*e*e,l,g,J
        mm=rc.mgf_moments(e,A(0),l,g,b);Y=mm[4]-2*f.h*mm[2]+f.h**2
    else:
        prm=ck.trbase.parameters(e,b,v);m,v,M,l,g,J=prm
        a=1-2*g;mm=f.normal_integrals((l+e)/a-b,1/a.sqrt(),f.d,4)
        Y=(mm[4]-2*f.h*mm[2]+f.h**2*mm[0])/mm[0]
    assert J>A('.004')
    Q=[F(r['q']) for r in rows]
    def trial(p,quartic):
        names=('fzp','fzm','fl','fg','k') if quartic else ('zp','zm','l','g')
        i=bisect_left(Q,p)
        if Q[i]==p:return [A(rows[i][k]) for k in names]
        w=rat((p-Q[i-1])/(Q[i]-Q[i-1]))
        return [A(rows[i-1][k])+w*(A(rows[i][k])-A(rows[i-1][k])) for k in names]
    zp,zm,ll,gg=trial(F('.005'),False);c=[((zp+zm)/2-e)/A('.005')**2,(ll-l)/A('.005')**2,(gg-g)/A('.005')**2]
    at=cv.central(A(0),prm,c);K=v*((2*e)**2-(2-v)**2)/(2-v)
    assert at[0].contains(0) and at[1].contains(0) and at[3].contains(0) and (2*at[2]).overlaps(K) and K<0 and at[4]<0
    N,Jpan=(22,6) if ind else (28,4)
    def quart(x,tr,der):
        zp,zm,l,g,k=tr;assert 2*g+4*k*f.h<0
        ans=(1-x).log()/2-(1+x).log()/2 if der else (A(2).log()+base.entropy((1+x)/2)-4*l*e-2*g*(4*e*e+v)+2*k*Y-2*J)
        for sign,z in ((1,zp),(-1,zm)):
            r=sign*x;vrow=approx(btxt,r,z,l,g,k,N,Jpan,der);lp,mean=vrow[:2];w=(1+r)/2
            if der:
                sc,dc=vrow[2:];ans+=sign*(lp/2+w*sc+(mean-2*z)*dc)
            else:ans+=-z*z/2+w*lp+(mean-2*z)**2/2
        return ans
    panels=[]
    def cover(lo,hi,center=False,depth=0):
        lb,ub=rat(lo),rat(hi);mid=(lo+hi)/2;x=rat((3*lo+5*hi)/8 if ind else mid);box=lb.union(ub)
        typ='central'
        try:
            if center:value=cv.central(box,prm,c)[4]
            else:
                tr=trial(mid,False);typ='quadratic'
                def qu(s,n):return rb.score(e,b,v,(l,g,J),s,tr,n) if ind else base.upper(s,prm,tr,False,n)
                value=qu(x,1)[0]+qu(box,2)[1]*(box-x)
                if not value<0 and F('.50')<mid<F('.945'):
                    tr=trial(mid,True);typ='direct'
                    value=quart(x,tr,False)+quart(box,tr,True)*(box-x)
            ok=value.is_finite() and value<0
        except (ArithmeticError,ValueError):ok=False
        if ok:
            panels.append((typ,lo,hi,math.nextafter(float(value.upper()),math.inf)));return
        if depth==18:raise ValueError(('uncovered',btxt,lo,hi,typ,value))
        cover(lo,mid,center,depth+1);cover(mid,hi,center,depth+1)
    cover(F(0),F('.1'),True)
    stop=F('.999');assert base.entropy((1-rat(stop))/2)<J
    cuts=[F(i,500) for i in range(50,500)]+[stop]
    for low,high in zip(cuts,cuts[1:]):cover(low,high)
    assert panels[0][1]==0 and panels[-1][2]==stop and all(u[2]==w[1] for u,w in zip(panels,panels[1:]))
    assert all(any(p[0]==k for p in panels) for k in ('central','quadratic','direct'))
    point=F('.781');tr=trial(point,True)
    valid=quart(rat(point),tr,False);tr[0]+=A('.12');mutant=quart(rat(point),tr,False)
    assert valid<0<mutant
    with (P/f'{mode}-{btxt}.csv').open('w') as out:
        w=csv.writer(out);w.writerow(['method','q_lo','q_hi','upper']);w.writerows(panels)
    print(mode,btxt,'J',J,'panels',len(panels),'direct',sum(p[0]=='direct' for p in panels),'q=.781',valid,'shift mutant FAIL',mutant,flush=True)
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2])
