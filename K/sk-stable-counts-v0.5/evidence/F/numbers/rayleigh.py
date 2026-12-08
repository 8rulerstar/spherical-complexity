"""Signed finite-depth Rayleigh perturbation of the variance-cap witnesses."""
from pathlib import Path
from fractions import Fraction
import csv
import sys
from flint import arb as A, arb_series as S, ctx
import certify as scalars

HERE=Path(__file__).absolute().parent
E=HERE.parents[1]/'E'
sys.path.insert(0,str(E/'lower/exact'))
from verify import orth,normal,cdf,entropy,log2,calc_row
from cap_verify import central
ctx.prec=150
ctx.cap=14
eta=A('.000025')
ray=-A('.0001')
qsmall=A('.025')

def qball(l,r):
    return A(l).union(A(r))


def law_parameters(energy,inc):
    e=A(energy)
    m=2*e
    v=2-m+inc
    def equation(t):
        c,z,w,d=scalars.moments(t)
        return v*z*z-m*m*w
    t=scalars.increasing_crossing(equation,0,3)
    c,z,w,d=scalars.moments(t)
    b=z/m
    ell=t*b-e
    gam=(1-b*b)/2
    J=(2*c/b).log()+(1-t*d-v)/2-e*e
    assert gam<0
    return m,v,m*m+v,ell,gam,J


def series(x,dx=0):
    return S([x,dx],prec=2)


def gaussian(q,z,ell0,gam0,e):
    ell=ell0+(A('.54')-A('.8')*(e-A('.70')))*q*q
    gam=gam0+(e-1)*q*q
    u,w=1+q,1-q
    vp,vm=u/(1-2*gam*u),w/(1-2*gam*w)
    V,W=(vp+vm)/2,(vp-vm)/2
    sig=V.sqrt()
    d=(z/u+ell)*vp
    t=d/sig
    r=W/V
    P=orth(t,r,2)
    b1=normal(t)*cdf(t*((1-r)/(1+r)).sqrt())/sig
    b12=(-t*t/(1+r)).exp()/(2*A.pi()*(1-r*r).sqrt())/V
    b11=-t*b1/sig-r*b12
    mean=d+vp*b1/P
    offset=d-2*e
    mixed=offset*offset+W+(2*offset*vp*b1+2*V*W*b11+(V*V+W*W)*b12)/P
    return mean,mixed


def response(par,parts=180):
    m,v,_,ell,gam,_=par
    e=m/2
    xr,yr=None,None
    for k in range(parts):
        q=qsmall*(A(-1)+A(2*k)/parts).union(A(-1)+A(2*(k+1))/parts)
        trial=e+e*v*q/(2-v)
        tmean,_=gaussian(series(q),series(trial),ell,gam,e)
        dz=abs(tmean[0]-2*trial).upper()
        z=trial+A(0,dz)
        assert abs(2*z-m)<A('.1')
        az,_=gaussian(series(q),series(z,1),ell,gam,e)
        au,_=gaussian(series(q,1),series(z),ell,gam,e)
        assert 2-az[1]>A('.8')
        der=au[1]/(2-az[1])
        _,prod=gaussian(series(q,1),series(z,der),ell,gam,e)
        x=(2*z+2*(1+q)*der-m)/v.sqrt()
        y=(prod[0]+(1+q)*prod[1])/v
        xr=x if xr is None else xr.union(x)
        yr=y if yr is None else yr.union(y)
    q=qball(0,qsmall)
    Q=1-q*q
    mur=m*xr*xr/Q+2*v.sqrt()*xr*(yr+q*q*xr*xr/Q-1)/Q
    assert abs(xr)<2 and abs(yr)<2
    print('canonical x/q',xr,'y/q',yr,'Rayleigh mean/q² lower',mur.lower(),flush=True)
    assert mur>A('.12')
    gx=2*(m*xr+v.sqrt()*(yr-1))/Q+6*v.sqrt()*q*q*xr*xr/(Q*Q)
    gy=2*v.sqrt()*xr/Q
    return mur, abs(gx).upper()+abs(gy).upper()


def quartic(par):
    m,v,_,ell,gam,J=par
    e=m/2
    trial=(e-1,A('.54')-A('.8')*(e-A('.70')),e-1)
    zero=central(A(0),par,trial,10)
    quadratic=v*(2-v+m)*(m+v-2)/(2*(2-v))
    assert zero[2].overlaps(quadratic) and zero[0].contains(0)
    assert all(zero[j].contains(0) for j in (1,3,5,7,9))
    upto=A('.1')
    base=zero[4]+zero[6].max(A(0))*upto**2+zero[8].max(A(0))*upto**4
    upper=A(0)
    for panel in range(12):
        q=A(panel)/120
        qb=q.union(A(panel+1)/120)
        d=central(qb,par,trial,11)[10]
        assert d.is_finite()
        upper=upper.max(d)
    coeff=base+upper*upto**6
    print('quadratic',quadratic,'quartic envelope',coeff,flush=True)
    assert quadratic<eta and coeff<-A('.000016')
    return quadratic,coeff


def midpoints(energy,par,Jraw):
    e=Fraction(energy)
    m,v,M,ell,gam,J=par
    best=A(-1)
    n=0
    # Re-evaluate the archived trials directly at the changed moments and exact depth.
    with (E/'map/middle-boxes.csv').open() as source:
        trials=list(csv.DictReader(source))
    all_ranges=[]
    def rational(q):
        return A(q.numerator)/q.denominator
    for row in trials:
        if not Fraction(row['e_lo'])<=e<=Fraction(row['e_hi']):
            continue
        lo,hi=map(Fraction,(row['q_lo'],row['q_hi']))
        zplus,zminus,l,g=map(A,(row[k] for k in
                                ('trial_z_plus','trial_z_minus','trial_linear','trial_quadratic')))
        assert g<=0
        def trial(q,d):
            x=S([q,1],prec=d)
            return (log2+entropy((1+x)/2)+calc_row(zplus+0*x,x,l,g,d)
                    +calc_row(zminus+0*x,-x,l,g,d)-2*l*m-2*g*M-2*Jraw)
        left,right=map(rational,(lo,hi))
        mid=(left+right)/2
        val=trial(mid,1)[0]+trial(left.union(right),2)[1]*(left.union(right)-mid)
        assert val<0,(e,lo,hi,val)
        best=best.max(val);n+=1
        all_ranges.append((lo,hi))
    far=Fraction('.1')
    for lo,hi in sorted(all_ranges):
        assert lo<=far
        far=max(far,hi)
    assert far==Fraction('.998')
    print('middle',n,'intervals; max upper',best.upper(),'Hamming',entropy(A('.001'))-Jraw,flush=True)
    assert entropy(A('.001'))<Jraw
    return n


def central_coefficient(quad, mu, derivative_bound, rayleigh_target, chi):
    return quad + rayleigh_target*mu + rayleigh_target**2*(10+derivative_bound**2/(2*chi))


def main():
    assert __debug__
    ctx.prec=260
    records=[]
    for energy in scalars.DEPTHS:
        par=law_parameters(energy,eta)
        base=law_parameters(energy,A(0))
        Jraw=par[-1]-ray*ray/4
        print('depth',energy,'J',Jraw,'improvement',Jraw-base[-1],flush=True)
        assert Jraw>base[-1]+A('1e-13')
        mu,C1=response(par)
        quad,q4=quartic(par)
        chi=A('.030')
        # For the clipped signed product the Lipschitz constant is sqrt(2)*1.1/(v*sqrt(n)).
        ctest=par[1]**2/(8*(1+qsmall)*A('1.1')**2)
        assert ctest>chi
        assert 4*abs(ray)+3*ray*ray<chi/2
        coef=central_coefficient(quad,mu,C1,ray,chi)
        no_ray=central_coefficient(quad,mu,C1,A(0),chi)
        assert no_ray>0 and coef<0
        print('without Rayleigh constraint the same quadratic test fails:',no_ray.lower(),flush=True)
        print('C1',C1,'effective q² upper',coef.upper(),'moderate upper/q⁴',
              (quad/qsmall**2+q4+ray*ray/(2*qsmall**4)).upper(),flush=True)
        assert coef<0
        assert quad/qsmall**2+q4+ray*ray/(2*qsmall**4)<0
        n=midpoints(energy,par,Jraw)
        us=scalars.point(energy)['U']
        records.append((energy,*(val for ball in (Jraw,Jraw-base[-1],us-Jraw)
                                  for val in scalars.corners(ball)),n))
    assert [r[-1] for r in records]==[163,161,171,192,233]
    with (HERE/'improved.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['e','lower_lo','lower_hi','gain_lo','gain_hi','width_lo','width_hi','middle_boxes'])
        writer.writerows(records)


if __name__=='__main__':
    main()
