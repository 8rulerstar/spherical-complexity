"""Analytic leading coefficient of the optimized zero-slack pressure."""
from fractions import Fraction as F
from pathlib import Path
from multiprocessing import Pool
import os,sys,csv,gzip,io
P=Path(__file__).absolute().parent
E=P.parents[1]
sys.path[:0]=[str(E/'map'),str(E/'correction/cover')]
import contact
import alternate
import slab
from flint import arb as A,arb_mat,arb_series as S,ctx

def jet(x,k=5):
    return S([x],prec=k)
def coefficient(par,second,tilt=False):
    # Profile the quadratic residual gradient at the calibrated shift tangent.
    m,v,M,l,g,J=par;e=m/2;speed=e*v/(2-v)
    block=alternate.block if second else contact.block
    order=5;q=S([0,1],prec=order)
    zp=e+speed*q;zm=e-speed*q
    u,mu,mu2=block(zp,q,jet(l),jet(g),order)
    w,nu,nu2=block(zm,-q,jet(l),jet(g),order)
    wp=(1+q)/2;wm=1-wp
    val=alternate.entropy(wp)-(zp*zp+zm*zm)/2+wp*u+wm*w
    residual=contact.vec([z[2] for z in (
            mu-2*zp,nu-2*zm,2*(wp*mu+wm*nu-m),2*(wp*mu2+wm*nu2-M))])
    # At zero the single-site moments are sufficient for the saddle Hessian.
    a=1-2*g;k=e+l
    moments=[A(1),m]
    for i in (2,3,4):moments.append((k*moments[-1]+(i-1)*moments[-2])/a)
    cov12=moments[3]-m*moments[2];var2=moments[4]-moments[2]**2
    h=arb_mat([[v-2,0,v,cov12],[0,v-2,v,cov12],
               [v,v,2*v,2*cov12],[cov12,cov12,2*cov12,2*var2]])
    # q=0, independent tilted coordinates per block, shared mean shift of the two rows.
    adjustment=h.solve(residual)
    if tilt:return -adjustment[3,0]
    gain=(residual.transpose()*adjustment)[0,0]/2
    return val[4]-gain
def params(t,eps):
    return slab.curve(t,eps)
def cover_job(args):
    left,right,second=args;ctx.prec=143 if second else 118;ctx.cap=6
    stack=[(left,right)];results=[]
    while stack:
        lo,hi=stack.pop();t=slab.box(lo,hi)
        try:
            alpha=coefficient(params(t,A(0)),second)
            ok=alpha.is_finite() and alpha<A('-.0001')
        except (ArithmeticError,ValueError,ZeroDivisionError):ok=False
        if ok:results.append((lo,hi,float(alpha.upper())));continue
        assert hi-lo>F('1e-8'),(lo,hi)
        mid=(lo+hi)/2;stack.extend([(mid,hi),(lo,mid)])
    return results

def run(second):
    a,b=F('1.08816'),F('1.87')
    t=[a+(b-a)*i/(63 if second else 64) for i in range((63 if second else 64)+1)]
    assert params(slab.rat(a),A(0))[0]/2<slab.rat('.67213297588') and params(slab.rat(b),A(0))[0]/2>slab.rat('.74564468')
    with Pool(int(os.environ.get('COVER_THREADS',4))) as pool:
        rows=[entry for grp in pool.imap(cover_job,[(lo,hi,second) for lo,hi in zip(t,t[1:])]) for entry in grp]
    assert rows[0][0]==a and rows[-1][1]==b and all(u[1]==v[0] for u,v in zip(rows,rows[1:]))
    print('independent correlation integral' if second else 'Owen integral','quartic coefficient upper',max(row[-1] for row in rows),'shape panels',len(rows))
    for depth in ['.70','.74','.74564467728']:
        e=F(depth);prm=slab.prm(e,F(0))
        # Check the moment Hessian against automatic differentiation at a point.
        orig=contact.block
        if second:contact.block=alternate.block
        H,_,_,_=contact.Hess([prm[0]/2,prm[0]/2,prm[3],prm[4]],A(0),slab.rat(e))
        contact.block=orig
        cov2=((prm[0]/2+prm[3])*(prm[1]+prm[0]**2)+2*prm[0])/(1-2*prm[4])-prm[0]*(prm[1]+prm[0]**2)
        assert H[0,0].overlaps(prm[1]-2) and H[1,3].overlaps(cov2)
        alpha=coefficient(prm,second)
        print('e',depth,'optimized q^4 coefficient',alpha)
        if depth=='.74':
            assert alpha>A('-.1') and alpha<0
            print('mutated assertion alpha <= -.1 rejected')
    # The one-state multiplier vanishes at the left critical energy.
    # Check the direction of its even perturbation there against the hard constraint.
    t0=slab.rat(F('1.08816')).union(slab.rat(F('1.08818')))
    assert params(slab.rat(F('1.08816')),A(0))[0]/2<slab.rat(F('.67213297588087'))
    assert params(slab.rat(F('1.08818')),A(0))[0]/2>slab.rat(F('.67213297588089'))
    g2=coefficient(params(t0,A(0)),second,True)
    assert g2<0
    print('critical energy coefficient of q squared in the pair variance multiplier',g2)

    with gzip.GzipFile(P/('quartic-replay.csv.gz' if second else 'quartic.csv.gz'),'wb',mtime=0) as raw,io.TextIOWrapper(raw,encoding='utf8',newline='') as f:
        out=csv.writer(f);out.writerow(('t_lo','t_hi','coefficient_upper_display'));out.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    run('--replay' in sys.argv)
