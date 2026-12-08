"""Outward checks for translated four-moment laws. Rational panel endpoints."""
from pathlib import Path
import csv, gzip, sys, math, importlib.util, argparse
from fractions import Fraction as F
from bisect import bisect_left
from concurrent.futures import ProcessPoolExecutor

P=Path(__file__).absolute().parent
E=P.parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(E/'refinements'))
import positive_cert as pc, certify as f, cap_verify as cv, verify as base
A,rat=f.A,pc.rat

def load_file(name,path):
    sp=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(sp);sp.loader.exec_module(mod)
    return mod

trbase=load_file('translated_base',E/'translated/verify.py')
def away_bound(alpha,e,b,prm):
    """Valid for 0<=alpha<=(1-qtail)/2, control via monotone binary entropy."""
    m,v,M,l,g,J=prm
    logp=J-A(2).log()+e**2/2+l*m+g*M
    l,g=l/2,g/2
    a=A(0).union(alpha);u=2*a
    tilt_test=b*(1-4*g*u)-2*u*l
    assert tilt_test>0
    extra=-b*b*(1-4*g*u)/4+u*b*l-u*((1-2*g*u)*(1-2*g*(2-u))).log()/4
    return -J+base.entropy(alpha)-a*logp+e*e*a*a/2+extra

def endpoint(data):
    (ind,rows)=data
    if ind:
        rc=load_file('independent_moments',E/'refinements/recheck.py')
        rb=load_file('independent_single',E/'translated/recheck.py')
        f.ctx.prec=154;f.ctx.cap=10
    else:f.ctx.prec=125;f.ctx.cap=6
    family,side=rows[0]['family'],rows[0]['side']
    rows=sorted(rows,key=lambda r:F(r['q']))
    e,b,s=[A(rows[0][k]) for k in ('e','b','slack')];v=2-2*e-s
    pc.positive.b=b;cv.calc_row=base.calc_row=pc.positive.row
    if ind:
        l,g,J=rb.one(e,b,v);prm=(2*e,v,v+4*e**2,l,g,J)
        mm=rc.mgf_moments(e,A(0),l,g,b);Y0=mm[4]-2*f.h*mm[2]+f.h**2
    else:
        prm=trbase.parameters(e,b,v);m,v,M,l,g,J=prm
        a=1-2*g;mu=(l+e)/a
        mm=f.normal_integrals(mu-b,1/a.sqrt(),f.d,4)
        Y0=(mm[4]-2*f.h*mm[2]+f.h**2*mm[0])/mm[0]
    assert J>0
    qq=[F(r['q']) for r in rows]
    vals=[tuple(A(r[k]) for k in ('zp','zm','l','g')) for r in rows]
    def trial(q):
        i=bisect_left(qq,q)
        if qq[i]==q:return vals[i]
        assert 0<i<len(qq)
        w=rat((q-qq[i-1])/(qq[i]-qq[i-1]))
        return tuple(x+w*(y-x) for x,y in zip(vals[i-1],vals[i]))
    zp,zm,ll,gg=trial(F('.005'))
    c=[((zp+zm)/2-e)/A('.005')**2,(ll-l)/A('.005')**2,(gg-g)/A('.005')**2]
    at=cv.central(A(0),prm,c);K=v*((2*e)**2-(2-v)**2)/(2-v)
    assert at[0].contains(0) and at[1].contains(0) and (2*at[2]).overlaps(K) and K<0 and at[3].contains(0) and at[4]<0
    # Prescribe ordered tail options so the integral is used only as far as needed.
    for stop in map(F,['.998','.999','.9993','.9995','.9997']):
        a=(1-rat(stop))/2
        if base.entropy(a)<J:tail=base.entropy(a)-J;break
        tail=away_bound(a,e,b,prm)
        if tail<0:break
    assert tail<0,(family,side,tail)
    panels=[]
    def cover(lo,hi,method=None,depth=0):
        low,high=rat(lo),rat(hi);cell=low.union(high)
        center=(lo+hi)/2
        x=rat((3*lo+5*hi)/8 if ind else center)
        try:
            if method=='central':kind=method;val=cv.central(cell,prm,c)[4]
            else:
                tr=trial(center);kind='quad'
                def middle(z,ord):
                    return rb.score(e,b,v,(l,g,J),z,tr,ord) if ind else base.upper(z,prm,tr,False,ord)
                val=middle(x,1)[0]+middle(cell,2)[1]*(cell-x)
                if not val<0 and F('.63')<center<F('.9'):
                    kind='four'
                    if ind:
                        z,y,ll,gg=tr
                        val+=rc.correction(z,cell,ll,gg,b)+rc.correction(y,-cell,ll,gg,b)+2*f.k*Y0
                    else:val=f.full(x,prm,tr,Y0,1,b)[0]+f.full(cell,prm,tr,Y0,2,b)[1]*(cell-x)
            ok=val.is_finite() and val<0
        except (AssertionError,ArithmeticError,ValueError):ok=False
        if ok:
            panels.append((kind,lo,hi,math.nextafter(float(val.upper()),math.inf)));return
        if depth==25:raise ArithmeticError((family,side,lo,hi,method))
        cover(lo,center,method,depth+1);cover(center,hi,method,depth+1)
    cover(F(0),F('.1'),'central')
    cuts=[F(i,500) for i in range(50,500)]+[z for z in map(F,['.999','.9993','.9995','.9997']) if z<=stop]
    for low,high in zip(cuts,cuts[1:]):cover(low,high)
    assert panels[0][1]==0 and panels[-1][2]==stop and all(x[2]==y[1] for x,y in zip(panels,panels[1:]))
    # Perturb an actual central fourth derivative and a correlated-row trial.
    assert at[4]>A('-1')
    q=F('.775');tr=list(trial(q));nom=f.full(rat(q),prm,tr,Y0,1,b)[0]
    tr[0]+=A('.35');bad=f.full(rat(q),prm,tr,Y0,1,b)[0]
    assert nom<0 and bad>0,(nom,bad)
    print('replay' if ind else 'primary',family,side,'J',J,'stop',stop,'tail',tail,'boxes',len(panels),'K',K,'mutant',bad,flush=True)
    row=(family,side,rows[0]['e'],rows[0]['b'],rows[0]['slack'],math.nextafter(float(J.lower()),-math.inf),math.nextafter(float(J.upper()),math.inf),stop,math.nextafter(float(tail.upper()),math.inf),len(panels))
    return row,panels

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--independent',action='store_true');parser.add_argument('--workers',type=int,default=4);parser.add_argument('--families',nargs='*');args=parser.parse_args()
    rows=list(csv.DictReader((P/'trials.csv').open()))
    keys=list(dict.fromkeys((r['family'],r['side']) for r in rows if not args.families or r['family'] in args.families))
    assert len(keys)==(2*len(args.families) if args.families else 20)
    sets=[[r for r in rows if (r['family'],r['side'])==key] for key in keys]
    assert all(len(s)==503 for s in sets)
    prefix='replay' if args.independent else 'primary'
    if args.families:prefix+='-'+'-'.join(args.families)
    with ProcessPoolExecutor(args.workers) as pool, gzip.open(P/(prefix+'-boxes.csv.gz'),'wt') as bf,(P/(prefix+'-bounds.csv')).open('w') as sf:
        out,pan=csv.writer(sf),csv.writer(bf)
        out.writerow(['family','side','e','b','slack','J_lo','J_hi','tail_q','tail_upper','panels']);pan.writerow(['family','side','test','q_lo','q_hi','upper'])
        for row,panels in pool.map(endpoint,[(args.independent,s) for s in sets]):
            out.writerow(row);sf.flush();pan.writerows([*row[:2],*p] for p in panels)
if __name__=='__main__':main()
