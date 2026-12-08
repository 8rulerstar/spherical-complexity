"""Independent physical half-line integral of each signed spin weight."""
import math
from scipy.integrate import quad
from scipy.optimize import root,brentq
from scipy.special import ndtr
from numpy.polynomial.hermite_e import hermegauss

def phi(x):return math.exp(-x*x/2)/math.sqrt(2*math.pi)

def run(e,theta):
    m,d=2*e,2-2*e
    def saddle(x):
        t,v=x
        u=v/d-1; a=1+u*u/v
        ell=phi(t)/ndtr(t)
        return ((t+ell)/math.sqrt(a)-m,(1-ell*(ell+t))/a-v)
    t,v=root(saddle,[1.2,.67],tol=1e-11).x
    assert max(map(abs,saddle((t,v))))<1e-13
    u=v/d-1; p=u/(d+u); a=math.sqrt(p)
    m0=(m-2*p)/(1-p); v0=(m*m+v-4*p)/(1-p)-m0*m0
    K=(2-m0)*a; B=math.sqrt((1-p)*v0)
    l,eta,zeta,lc=theta;c=math.exp(lc)
    def weight(z):
        cutoff=-(m0+K*z)/B
        def integrand(g):
            return math.exp(l*z-c*g*g/2+(eta+zeta*z)*g)/math.sqrt(2*math.pi)
        # Shift the variable to the lower end to ensure the Gaussian center is sampled.
        return quad(integrand,cutoff,max(14.,cutoff+12),epsabs=1e-24,epsrel=2e-13)[0]
    def calc(order):
        inside=corr=q=0.
        zs,ws=hermegauss(order)
        for z,w in zip(zs,ws/math.sqrt(2*math.pi)):
            s,h=weight(z),weight(-z);t=(s-h)/(s+h)
            inside+=w*math.log(s+h);corr+=w*z*t;q+=w*t*t
        # Alternative formula from reverse KL integral of the complementary spin profile.
        r=m-v/d
        def integrand(theta):
            if theta==0:return 0.
            x=2*math.cos(theta); y=4*math.sin(theta/2)**2
            return math.sin(theta)**2/math.pi*math.log(y*(1+r*r-r*x)*(1-p)/d)
        I0=quad(integrand,0,math.pi,epsabs=2e-14,epsrel=2e-13)[0]
        A=-I0-l*a+(c-1)/2+inside
        V=q-corr*corr
        return A,V
    A,V=calc(150);B2,V2=calc(180)
    print(e,A,V,B2,V2,flush=True)

    assert max(abs(A-B2),abs(V-V2))<2e-12
    def moment(t,power):
        zmax=1/t
        fn=lambda z:2*phi(z)*(z*min(1,t*z) if power==1 else min(1,t*z)**2)
        return quad(fn,0,zmax,epsabs=1e-14)[0]+quad(fn,zmax,15,epsabs=1e-14)[0]
    t=brentq(lambda t:moment(t,1)-a,.02,8,xtol=1e-14);Q=moment(t,2)
    qforced=p+(math.sqrt(V)-math.sqrt(.00002))**2
    lower=(math.sqrt(V)-math.sqrt(Q-p))**2/2
    print(e,'A',A,'V',V,'Q',Q,'qforce',qforced,'entropy price at Q',lower)
    return A,V,Q,lower,qforced

if __name__=='__main__':
    for e,theta,refs in [(.72,(.59808306,-.21110477,.12280158,-.27045056),(.07916030498452564,.0092940675118515,.2707000259385401,.00038157720674194,.27442105782044133)),(.75,(.93875043,-.18589923,.12208688,-.19655327),(.03968436058629239,.0323351559285752,.4147979354770074,.00032191286030870,.421691146936126))]:
        vals=run(e,theta)
        assert max(abs(v-ref) for v,ref in zip(vals,refs))<2.e-12
