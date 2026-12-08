"""[구간산술 인증] Positive-margin two-replica dual from zero to the Hamming tail."""
import sys,csv
from bisect import bisect_left
sys.dont_write_bytecode=True
from pathlib import Path
from fractions import Fraction
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parents[1]/'lower'/'exact'))
import importlib.util
path=HERE.parents[1]/'lower'/'exact'/'verify.py'
sp=importlib.util.spec_from_file_location('base_verifier',path)
base=importlib.util.module_from_spec(sp);sp.loader.exec_module(base)
from one_and_tail import single
A=base.A
S=base.S
b=A('.1')
def row(z,r,lam,g,order):
    # Replace X by X-b before completing the square; retain the original common shift cost.
    u,w=1+r,1-r
    vp,vm=u/(1-2*g*u),w/(1-2*g*w)
    sigma=((vp+vm)/2).sqrt()
    corr=(vp-vm)/(vp+vm)
    c=z-b
    h=c/u+lam+2*b*g
    m=h*vp
    t=m/sigma
    prob=base.orth(t,corr,order)
    mean=b+m+vp*base.normal(t)*base.cdf(t*((1-corr)/(1+corr)).sqrt())/(sigma*prob)
    J=-c*c/u-((1-2*g*u)*(1-2*g*w)).log()/2+h*h*vp+prob.log()+2*(lam*b+g*b*b)
    return -z*z/2+u*J/2+(mean-2*z)**2/2
base.calc_row=row

def cv(x):return A(str(x.lower)).union(A(str(x.upper)))
def rat(x):return A(x.numerator)/x.denominator
def verify(bval,slack,close):
    global b
    b=A(bval)
    rows=[r for r in csv.DictReader((HERE/'dual.csv').open()) if r['slack']==str(float(slack)) and r['b']==str(float(bval))]
    ts,l,g,s,K=single(slack,bval)
    e=A('.75');m=2*e;v=2-m-A(slack);M=m*m+v
    prm=(m,v,M,cv(l),cv(g),cv(s))
    assert prm[4]<0 and prm[5]>0
    zero=2*base.upper(A(0),prm,None,True,3)[2]
    assert zero.overlaps(cv(K)) and zero<0
    records=[];counts=[0,0]
    abscissae=[Fraction(r['q']) for r in rows]
    vals=[tuple(A(r[key]) for key in ('plus','minus','lam','gam')) for r in rows]
    def interpolate(c):
        j=bisect_left(abscissae,c)
        if abscissae[j]==c:return vals[j]
        w=rat((c-abscissae[j-1])/(abscissae[j]-abscissae[j-1]))
        return tuple(a+w*(b-a) for a,b in zip(vals[j-1],vals[j]))
    def cover(lo,hi,trial=None,depth=0):
        mid=(rat(lo)+rat(hi))/2
        cell=rat(lo).union(rat(hi))
        idx=int(trial is not None);counts[idx]+=1
        if trial is not None:trial=interpolate((lo+hi)/2)
        try:
            if trial is None:
                val=2*base.upper(cell,prm,None,True,3)[2]
            else:
                constant=base.upper(mid,prm,trial,False,1)[0]
                derivative=base.upper(cell,prm,trial,False,2)[1]
                val=constant+derivative*(cell-mid)
            accepted=val.is_finite() and val<0
        except (ArithmeticError,ValueError,ZeroDivisionError):
            accepted=False
        if accepted:
            records.append(('middle' if idx else 'center',lo,hi,float(val.upper())));return
        if depth>=22:raise RuntimeError((slack,'panel',lo,hi,trial))
        cut=(lo+hi)/2
        cover(lo,cut,trial,depth+1);cover(cut,hi,trial,depth+1)
    f=Fraction
    central=f(1,100) if slack!='.0001' else f(1,500)
    cover(f(0),central)
    for k in range(int(central*500),499):
        r=rows[k+1]
        assert f(r['q'])==f(2*k+1,1000)
        cover(f(2*k,1000),f(2*k+2,1000),tuple(A(r[key]) for key in ('plus','minus','lam','gam')))
    cuts=[f('.998'),f('.9992'),f('.9996'),f('.99975'),f(close)]
    cuts=sorted(set(x for x in cuts if x<=f(close)))
    for lo,hi in zip(cuts,cuts[1:]):
        r=min(rows,key=lambda x:abs(f(x['q'])-(lo+hi)/2))
        cover(lo,hi,tuple(A(r[key]) for key in ('plus','minus','lam','gam')))
    assert records[0][1]==0 and records[-1][2]==f(close) and all(a[2]==b[1] for a,b in zip(records,records[1:]))
    assert base.entropy((1-rat(f(close)))/2)<prm[-1]
    print('[구간산술 인증]',slack,'central half derivative at zero',zero/2,'entropy',prm[-1],'endpoint',close)
    for branch in ('center','middle'):
        h=[r[3] for r in records if r[0]==branch]
        print('[구간산술 인증]',slack,branch,'leaves',len(h),'maximum displayed upper',max(h),'tested',counts[int(branch=='middle')])
    with (HERE/('boxes-'+slack+'.csv')).open('w') as out:
        w=csv.writer(out);w.writerow(('branch','q_low','q_high','upper_display'))
        w.writerows(records)
    # Use the same tangent-majorant computation on a perturbed Gaussian shift.
    test=next(r for r in rows if f(r['q'])==f('.779'))
    original=[A(test[k]) for k in ('plus','minus','lam','gam')]
    basepass=base.upper(A('.779'),prm,original,False,1)[0]
    assert basepass<0
    original[0]+=A('.10')
    changed=base.upper(A('.779'),prm,original,False,1)[0]
    assert changed>0
    print('FAIL, perturbed dual gaussian shift still certifies negativity at .779:',changed,'baseline',basepass)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    for bval,d,tail in [('.10','.001','.9997'),('.10','.0025','.9998'),('.093','.0001','.9994')]:
        verify(bval,d,tail)
