"""Independent pure-Arb pair integrals with exact Taylor coefficients of the precision matrix."""
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_left
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import csv,sys,math,os
from flint import arb as A,arb_series as S,ctx
P=Path(__file__).absolute().parent
from single4 import params
from enclosure import errors
b,e=A('.001'),A('.75')
N,parts=24,5
family=os.environ.get('QUARTIC_FAMILY')
if family:
    import translations
    config,_=translations.make(family,os.environ['QUARTIC_SIDE']);e,b=A(config['e']),A(config['b']);prefix=config['tag']
else:prefix='altered'
def rat(q):return A(q.numerator)/q.denominator
@lru_cache(None)
def constants():
    ctx.prec=146;ctx.cap=6
    return config['parameters'](True) if family else params(True)
@lru_cache(None)
def nodes(N,parts):
    z=[A.legendre_p_root(N,i,weight=True) for i in range(N)];w=(9-b)/parts
    x=[(b+(j+(t+1)/2)*w,p*w/2) for j in range(parts) for t,p in z]
    return [(t,wt,((t-b-A('2.3'))**2-A('1.82'))**2) for t,wt in x]
def row(r,z,slope,l,g,k,order):
    ctx.cap=6
    qs=S([r,1],prec=order);zs=S([z,slope],prec=order)
    D=1-qs*qs;inv=1/(1+qs)
    cf=[-D.log()/2-(2*A.pi()).log()-zs*zs*inv,l+zs*inv,g-1/(2*D),qs/D]
    co=[[c[t] for c in cf] for t in range(order)]
    vals=[A(0) for j in range(order)];timesx=vals.copy()
    N,parts=(40,7) if abs(r)>A('.987') else ((32,6) if abs(r)>A('.955') else (24,5))
    X=nodes(N,parts)
    normal=-(1-r*r).log()/2-(2*A.pi()).log();iv=1/(4*(1+r));iw=1/(4*(1-r))
    for i,(x,wx,px) in enumerate(X):
        # Isolate all one-coordinate quadratic and quartic terms.
        for j in range(i+1):
            y,wy,py=X[j];sx=x+y;ss=x*x+y*y;xy=x*y
            ps=[cc[0]+cc[1]*sx+cc[2]*ss+cc[3]*xy for cc in co]
            if family and (r.upper()-r.lower())>A('1e-12'):
                rotated=normal-iv*(sx-2*z)*(sx-2*z)-iw*(x-y)*(x-y)+l*sx+g*ss
                ps[0]=ps[0].intersection(rotated)
            wt=wx*wy*(1 if i==j else 2)*(ps[0]-k*(px+py)).exp()
            terms=[wt]
            if order>1:terms.append(wt*ps[1])
            if order>2:terms.append(wt*(ps[2]+ps[1]*ps[1]/2))
            for h,t in enumerate(terms):
                vals[h]+=t;timesx[h]+=t*sx/2
    err=errors(b,r,z,l,g,k,N,parts)
    if order>2:
        # On |r| < .1 the same analytic and tail bounds of the differentiated
        # curvature proof cover each coefficient after increasing this radius.
        assert abs(r)<A('.1')
        R=A('1.5');H=A('1.82');L=A(9);c=abs(r)
        M=(-l*l/(2*g)-g*R**2+4*k*R**2*(H+2*R**2)+R**2/(2*(1-c*c))).exp()/(2*A.pi()*(1-c*c).sqrt())
        span=(L-b)/parts
        quad=2*(L-b)**2*(span/R)**(2*N)*M*(L+R+1)*10**6/((2*N+1)*math.comb(2*N,N)**2)
        y=L-b-A('2.3');p9=l*L+g*L*L-k*(y*y-H)**2-(L-abs(z))**2/(2*(1+c))
        err=(quad+2*400*(10**6)**2*(p9-l*l/(2*g)).exp()).upper()
    v=S([t+A(0,err) for t in vals],prec=order);xm=S([t+A(0,err) for t in timesx],prec=order)
    if not v[0]>0:raise ValueError(str((r,z,vals[0],err,co[0],N,parts)))
    return -zs*zs/2+(1+qs)*v.log()/2+(xm/v-2*zs)**2/2

@lru_cache(None)
def inputdata():
    r=list(csv.DictReader((P/(config['trials'] if family else 'altered-trials.csv')).open()));return r,[F(x['q']) for x in r]
def trial(q):
    r,Q=inputdata();i=bisect_left(Q,q);names=('p','m','l','g','k')
    if Q[i]==q:return [A(r[i][n]) for n in names]
    w=rat((q-Q[i-1])/(Q[i]-Q[i-1]))
    return [A(r[i-1][n])+w*(A(r[i][n])-A(r[i-1][n])) for n in names]
def calc(args):
    typ,lo,hi=args;lo,hi=F(lo),F(hi);x=(lo+hi)/2
    l,g,k,M,v,Y,J=constants();a=e*v/(2-v)
    def rec(left,right,dep=0):
        box=rat(left).union(rat(right));c=rat((7*left+9*right)/16)
        try:
            if typ=='curvature':
                val=-1/(1-box*box)+sum(2*row(s*box,e+s*a*box,a,l,g,k,3)[2] for s in (-1,1))
            else:
                zp,zm,ll,gg,kk=trial(x)
                w=(1+c)/2
                val=A(2).log()-w*w.log()-(1-w)*(1-w).log()-4*ll*e-2*gg*M+2*kk*Y-2*J
                der=((1-box)/(1+box)).log()/2
                for s,z in ((1,zp),(-1,zm)):
                    val+=row(s*c,z,0,ll,gg,kk,1)[0]
                    der+=s*row(s*box,z,0,ll,gg,kk,2)[1]
                val+=der*(box-c)
        except (ArithmeticError,ValueError):val=A(float("nan"))
        if val.is_finite() and val<0:return 1
        assert dep<15,(typ,left,right,str(val))
        middle=(left+right)/2
        return rec(left,middle,dep+1)+rec(middle,right,dep+1)
    return lo,hi,typ,rec(lo,hi)
if __name__=='__main__':
    rows=list(csv.DictReader((P/(prefix+'-primary.csv')).open()))
    inp=[(r['method'],r['q_lo'],r['q_hi']) for r in rows if r['method']!='quadratic']
    assert len(inp)>100
    if not family:assert len(inp)==768
    output=P/((prefix+'-' if family else '')+'arb-replay.csv')
    existing=0
    if family and '--resume' in sys.argv and output.exists():
        with output.open() as f:
            for j,r in enumerate(csv.DictReader(f)):
                assert (r['method'],r['q_lo'],r['q_hi'])==inp[j] and int(r['leaves'])>0
                existing+=1
    with ProcessPoolExecutor(6) as ex,output.open('a' if existing else 'w') as f:
        w=csv.writer(f)
        if not existing:w.writerow(['q_lo','q_hi','method','leaves'])
        for i,item in enumerate(ex.map(calc,inp[existing:],chunksize=3)):
            w.writerow(item)
            if i%32==0:f.flush()
    print('validated',len(inp),'input panels',flush=True)
