"""Angular profile, shifted-threshold controls and direct full jet tests."""
from pathlib import Path
import sys
from math import sqrt, log, cos, sin, pi
import numpy as np
from scipy.integrate import quad
from flint import arb as R, ctx
from mpmath import mp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'pairs'))
import contact
ctx.prec=210
mp.dps=50

def profile_moments(m,t,kappa):
    d=2-m
    r=m-1-t
    alpha=t/(1-r)
    width=kappa*t*t
    edge_angle=2*np.arcsin(sqrt(width)/2)
    sem=lambda th:2/pi*sin(th)**2
    atom_bin=quad(sem,0,edge_angle,epsabs=1e-25)[0]
    def moment(j):
        # Factoring sin(theta/2) cancels the integrable edge singularity.
        integrand=lambda th:(2/pi*d*cos(th/2)**2/((1-r)**2+4*r*sin(th/2)**2))*(2*cos(th))**j
        cont=quad(integrand,0,pi,epsabs=1e-13)[0]
        mean_power=quad(lambda th:sem(th)*(2*cos(th))**j,0,edge_angle,epsabs=1e-25)[0]/atom_bin
        return cont+alpha*2**j, cont+alpha*mean_power
    raw,smeared=map(np.array,zip(*(moment(j) for j in range(3))))
    v=d*(1+t)
    assert np.max(abs(raw-np.array([1,m,m*m+v])))<2e-13
    assert abs(smeared[0]-1)<1e-13 and abs(smeared[1]-m)<=1.001*alpha*width
    assert abs(smeared[2]-raw[2])<=4.01*alpha*width
    cc=-(log(d))/2+(1+r*r)/4
    base=m*m/4+(v-1-log(v))/2
    cost=t*t/4-t/2+np.log1p(t)/2
    assert abs(cc-base-cost)<3e-15
    assert abs(raw[0]-alpha-1)>alpha*.999
    print('edge profile',m,t,kappa,'cost/t^3',cost/t**3,'mean error',smeared[1]-m)

def direct_jet(q,n=9,p=6):
    u=np.eye(n)[0];z=np.eye(n)[1];v=q*u+sqrt(1-q*q)*z
    P=np.eye(n)[1:]
    Q=np.concatenate(((sqrt(1-q*q)*u-q*z)[None,:],np.eye(n)[2:]))
    D=np.zeros((n,n))
    D[0,0]=q**p
    D[0,1:]=sqrt(p)*q**(p-1)*(Q@u)
    D[1:,0]=sqrt(p)*q**(p-1)*(P@v)
    D[1:,1:]=q**(p-1)*(P@Q.T)+(p-1)*q**(p-2)*np.outer(P@v,Q@u)
    singular=np.linalg.svd(D,compute_uv=False)
    assert singular[0] < 15*abs(q)**4
    assert singular[0] > abs(q)**5*3
    print('cross-jet',q,'operator norm/q^4',singular[0]/q**4)

def main():
    for theta in ('.01','.001','.0001'):
        profile_moments(1.4375,float(theta),.25)
    for q in (.02,.1,.2):
        direct_jet(q)
    for e in ('1.60','1.63','1.66'):
        ac=R(23)/16
        result=contact.quartic(R(e),ac,R('-.008'))
        assert result[0]
        bad=contact.quartic(R(e),ac,R('-.20'))
        assert not bad[0]
        x=(6*R(e)-4*contact.G*ac)/contact.XI2.sqrt()
        om=x*x/4-R(1)/2 if x<2 else None
        if om is None:
            resol=2/(x+(x*x-4).sqrt())
            om=resol*resol/2-resol.log()
        f=(1+(contact.XI2/contact.A).log())/2+om-ac*ac/4-(R(e)-contact.G*ac)**2/(2*contact.B)
        # Independent angular quadrature for the log potential.
        z=mp.mpf(e);a=mp.mpf(23)/16;g=mp.sqrt(mp.mpf('.35'))
        xb=(6*z-4*g*a)/mp.sqrt(mp.mpf('10.4'))
        panels=[0,mp.acos(xb/2),mp.pi] if abs(xb)<2 else [0,mp.pi]
        def integ(theta):
            dist=abs(xb-2*mp.cos(theta))
            return 2/mp.pi*mp.sin(theta)**2*mp.log(dist) if dist else mp.mpf(0)
        f2=(1+mp.log(mp.mpf('10.4')/mp.mpf('3.2')))/2+mp.quad(integ,panels)-a*a/4-(z-g*a)**2/mp.mpf('.6')
        assert abs(float(f)-float(f2))<1e-13
        print('all critical',e,'lower',f.str(24),'independent',mp.nstr(f2,25),'q^4 PASS',result[1],'FAIL witness x',bad[1])
if __name__=='__main__':main()
