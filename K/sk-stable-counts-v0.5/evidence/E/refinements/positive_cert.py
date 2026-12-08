"""Outward checks for a positive-margin, four-moment family at depth .75."""
import csv,sys
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
import certify as f
import cap_verify as cv
import verify as base
P=f.D
lib=P.parent/'pair-law/positive'
sys.path.insert(0,str(lib))
spec=spec_from_file_location('positive_base',lib/'verify.py')
positive=module_from_spec(spec);spec.loader.exec_module(positive)
from one_and_tail import single
from fractions import Fraction
A=f.A
f.ctx.cap=6
f.ctx.prec=125
def rat(x):return A(x.numerator)/x.denominator
def run(bstr):
    b=A(bstr);positive.b=b
    base.calc_row=cv.calc_row=positive.row
    ts,l0,g0,s0,K=single('0',bstr)
    l,g,s=(positive.cv(y) for y in (l0,g0,s0))
    m=A('1.5');v=A('.5');M=m*m+v;prm=(m,v,M,l,g,s)
    rows=[r for r in csv.DictReader((P/'positive-trials.csv').open()) if A(r['b']).overlaps(b)]
    assert len(rows)==503
    c=[A(rows[2][i]) for i in ('z2','l2','g2')]
    aa=1-2*g;mu=(l+m/2)/aa
    x=f.normal_integrals(mu-b,1/aa.sqrt(),f.d,4)
    y0=(x[4]-2*f.h*x[2]+f.h**2*x[0])/x[0]
    zero=cv.central(A(0),prm,c)
    assert all(j.contains(0) for j in list(zero)[:4]) and zero[4]<0
    panels=[]
    def split(low,high,i,depth=0):
        lo,hi=rat(low),rat(high);mid=(lo+hi)/2;box=lo.union(hi)
        try:
            if i is None:
                val=cv.central(box,prm,c)[4];kind='central'
            else:
                r=rows[i];tr=[A(r[k]) for k in ('a','bshift','l','g')]
                val=base.upper(mid,prm,tr,False,1)[0]+base.upper(box,prm,tr,False,2)[1]*(box-mid)
                kind='base'
                if not val<0 and .65<float(mid)<.89:
                    val=f.full(mid,prm,tr,y0,1,b)[0]+f.full(box,prm,tr,y0,2,b)[1]*(box-mid)
                    kind='four'
            ok=val.is_finite() and val<0
        except (ValueError,ArithmeticError):ok=False
        if ok:panels.append((kind,low,high,float(val.upper())))
        elif depth>=21:raise RuntimeError(('uncovered',bstr,low,high))
        else:
            middle=(low+high)/2;split(low,middle,i,depth+1);split(middle,high,i,depth+1)
    F=Fraction
    split(F(0),F('.1'),None)
    for i in range(50,499):split(F(2*i,1000),F(2*i+2,1000),i)
    tail=list(map(F,['.998','.999','.9992','.9995']))
    for i,(lo,hi) in enumerate(zip(tail,tail[1:])):split(lo,hi,499+i)
    assert f.entropy((1-rat(tail[-1]))/2)<s
    assert panels[0][1]==0 and panels[-1][2]==tail[-1] and all(x[2]==y[1] for x,y in zip(panels,panels[1:]))
    with (P/('positive-boxes-'+bstr+'.csv')).open('w') as out:
        w=csv.writer(out);w.writerow(['method','q_lo','q_hi','upper_display']);w.writerows(panels)
    for k in ('central','base','four'):
        vals=[r[3] for r in panels if r[0]==k];print(bstr,k,len(vals),max(vals))
    r=rows[389];q=A(r['q']);tr=[A(r[y]) for y in ('a','bshift','l','g')]
    val=f.full(q,prm,tr,y0,1,b)[0]
    without=base.upper(q,prm,tr,False,1)[0]
    tr[0]+=A('.1');bad=f.full(q,prm,tr,y0,1,b)[0]
    assert val<0 and without>0 and bad>0
    print(bstr,'J',s,'q=.779 quartic',val,'quadratic objective',without,'displaced FAIL',bad,flush=True)
if __name__=='__main__':
    for b in sys.argv[1:] or ['.09025','.09']:run(b)
