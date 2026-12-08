"""Complete all-overlap enclosure for a genuinely altered one-body quartic law."""
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_left
import csv,sys,math
P=Path(__file__).absolute().parent
from importlib.util import spec_from_file_location,module_from_spec
def load(name,path):
    s=spec_from_file_location(name,path);m=module_from_spec(s);s.loader.exec_module(m);return m
vv=load('point_checker',P/'verify.py')
from single4 import params
from enclosure import basecurvature,approx,A
base,rat,f,pc,cv=vv.base,vv.rat,vv.f,vv.pc,vv.cv
def run(ind,config=None):
    trial_file='altered-trials.csv' if config is None else config['trials']
    rows=list(csv.DictReader((P/trial_file).open()));Q=[F(r['q']) for r in rows]
    assert len(rows)>=501
    if ind:
        rb=load('other_single',vv.E/'translated/recheck.py');f.ctx.prec=154;f.ctx.cap=10
    else:f.ctx.prec=139;f.ctx.cap=6
    if config is None:
        l,g,k,M,v,Y,J=params(ind);e,b=A('.75'),A('.001');btxt='.001';stop=F('.998');tag='altered'
    else:
        l,g,k,M,v,Y,J=config['parameters'](ind);e=A(config['e']);btxt=config['b'];b=A(btxt);stop=F(config['stop']);tag=config['tag']
    assert k>=0 and 2*g+4*k*f.h<0 and v>0 and J>0
    a=e*v/(2-v)
    pc.positive.b=b;cv.calc_row=base.calc_row=pc.positive.row
    prm=(2*e,v,M,l,g,J)
    N,Jpan=(22,6) if ind else (28,4)
    def trial(q,quart):
        names=('p','m','l','g','k') if quart else ('bp','bm','bl','bg')
        i=bisect_left(Q,q)
        if Q[i]==q:return [A(rows[i][n]) for n in names]
        w=rat((q-Q[i-1])/(Q[i]-Q[i-1]))
        return [A(rows[i-1][n])+w*(A(rows[i][n])-A(rows[i-1][n])) for n in names]
    def quart(x,tr,der):
        zp,zm,ll,gg,kk=tr;assert 2*gg+4*kk*f.h<0
        ans=((1-x)/(1+x)).log()/2 if der else A(2).log()+base.entropy((1+x)/2)-4*ll*e-2*gg*M+2*kk*Y-2*J
        for sign,z in ((1,zp),(-1,zm)):
            r=sign*x
            n,p=(46,6) if abs(r)>A('.987') and not ind else ((40,7) if abs(r)>A('.987') else ((42,5) if abs(r)>A('.96') and not ind else ((32,6) if abs(r)>A('.96') else (N,Jpan))))
            lp,mean,*vv=approx(btxt,r,z,ll,gg,kk,n,p,der);ww=(1+r)/2
            if der:ans+=sign*(lp/2+ww*vv[0]+(mean-2*z)*vv[1])
            else:ans+=-z*z/2+ww*lp+(mean-2*z)**2/2
        return ans
    def curvature(box):
        return -1/(1-box*box)+sum(basecurvature(btxt,s*box,e,a,l,g,k,N,Jpan) for s in (-1,1))
    central=curvature(A(0));K=v*(4*e**2-(2-v)**2)/(2-v)
    assert central.overlaps(K) and central<0 and K<0
    panels=[]
    def cover(lo,hi,kind,depth=0):
        m=(lo+hi)/2;box=rat(lo).union(rat(hi));x=rat((3*lo+5*hi)/8 if ind else m)
        label=kind
        try:
            if kind=='curvature':value=curvature(box)
            else:
                # Use a plain quadratic trial if its upper is already negative, in
                # particular in the thin terminal portion of the sphere.
                tr=trial(m,False)
                def fn(q,n):
                    return rb.score(e,b,v,(l,g,J),q,tr,n) if ind else base.upper(q,prm,tr,False,n)
                value=fn(x,1)[0]+fn(box,2)[1]*(box-x)
                label='quadratic'
                if not value<0 and m<F('.995' if tag.startswith('family-4-') else '.989'):
                    tr=trial(m,True)
                    value=quart(x,tr,False)+quart(box,tr,True)*(box-x)
                    label='quartic'
        except (ArithmeticError,ValueError,AssertionError):value=A(float("nan"))
        if value.is_finite() and value<0:
            panels.append((label,lo,hi,math.nextafter(float(value.upper()),math.inf)));return
        if depth==17:raise ArithmeticError((lo,hi,label,value))
        cover(lo,m,kind,depth+1);cover(m,hi,kind,depth+1)
    center_end=F('.01') if tag in ('family-3-right','family-4-right') else F('.02')
    cover(F(0),center_end,'curvature')
    cuts=[F(i,500) for i in range(int(center_end*500),500)]
    cuts.extend(q for q in map(F,['.999','.9993','.9995','.9997']) if q<=stop)
    for lo,hi in zip(cuts,cuts[1:]):cover(lo,hi,'value')
    if tag=='family-4-right':
        from tail import calc
        good=calc(e,b,l,g,k,M,Y,J,stop,True);loose=calc(e,b,l,g,k,M,Y,J,stop,False)
        assert good<0<loose
        print('tail saving',good,'removed saving FAIL',loose,flush=True)
    else:assert base.entropy((1-rat(stop))/2)<J
    assert panels[0][1]==0 and panels[-1][2]==stop and all(u[2]==w[1] for u,w in zip(panels,panels[1:]))
    point=F('.821') if config is None else F('.91');tr=trial(point,True);before=quart(rat(point),tr,False);tr[1]+=A('.15');after=quart(rat(point),tr,False)
    assert before<0<after
    with (P/(tag+'-'+('replay' if ind else 'primary')+'.csv')).open('w') as out:
        w=csv.writer(out);w.writerow(['method','q_lo','q_hi','upper']);w.writerows(panels)
    print(tag,'energy',e,'J',J,'variance',v,'curvature',central,'boxes',len(panels),'quartic',sum(x[0]=='quartic' for x in panels),'q',point,before,'mutant FAIL',after)
if __name__=='__main__':run('--replay' in sys.argv)
