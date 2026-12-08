"""Numerical checks via spectral integration, Kronecker covariances and direct jet inversion."""
import numpy as np
import mpmath as mp
from scipy.linalg import block_diag

mp.mp.dps=55
def direct_rate(E,k,j,z):
    c=mp.mpf('.7'); b=1-c; g=mp.sqrt(c/2)
    def rho(t): return 2*mp.sin(t)**2/mp.pi
    def distribution(t):
        t2=mp.sin(t/2)**2
        return 2/mp.pi*mp.cos(t/2)**2*sum(w*(1-u)/((1-u)**2+4*u*t2) for w,u in [(1-z,k),(z,j)])
    nodes=[mp.mpf(0),mp.mpf('.005'),mp.mpf('.05'),mp.mpf('.5'),mp.pi]
    def moment(m):
        return mp.quad(lambda t: distribution(t)*(2*mp.cos(t))**m, nodes)
    a=moment(1);v=moment(2)-a*a
    assert abs(moment(0)-1)<mp.mpf('1e-50')
    ell=mp.quad(lambda t:rho(t)*mp.log(distribution(t)/rho(t)) if rho(t) and distribution(t) else 0,nodes)
    r=6*E-4*g*a; B=mp.mpf('10.4')
    poles=([0,mp.acos(r/(2*mp.sqrt(B))),mp.pi] if r<2*mp.sqrt(B) else [0,mp.pi])
    om=mp.quad(lambda t:rho(t)*mp.log(w) if (w:=abs(r-2*mp.sqrt(B)*mp.cos(t))) else 0,poles)
    J=(1-mp.log(6*b))/2+om-(E-g*a)**2/(2*b)-c*v/(6*b)+ell/2
    return J,a
def raw_direct(x,E,a):
    q=np.sqrt(x);t=np.sqrt(1-x);A=3.2
    # Coordinates (2,6 values, tangent gradient), both toward the other pole.
    qblock=np.array([[.7*q**2,0,1.4*q*t],[0,.3*q**6,1.8*q**5*t],
                     [1.4*q*t,1.8*q**5*t,(1.4+9*q**4)*(1-q*q)-q*(1.4*q+1.8*q**5)]])
    marg=np.diag([.7,.3,A]); full=np.block([[marg,qblock],[qblock,marg]])
    target=np.array([np.sqrt(.35)*a,E-np.sqrt(.35)*a,0])
    t2=np.tile(target,2)
    return np.log((1-x)/(1-((1.4*q+1.8*q**5)/A)**2))/2+(t2@np.linalg.solve(block_diag(marg,marg),t2)-t2@np.linalg.solve(full,t2))/2
def cross_test():
    rng=np.random.default_rng(12);p=6;b=.3;g=np.sqrt(.35);n=7
    mu=np.linspace(-1.9,1.92,n);U=rng.normal(size=n);U/=np.linalg.norm(U)
    V=rng.normal(size=n);V-=U*(U@V);V/=np.linalg.norm(V)
    # unequal marks are allowed in this test: regard two total energies as free.
    for q in [.07,.24,.41,-.31]:
        W=q*U+np.sqrt(1-q*q)*V
        E1,E2=1.60,1.66;a1=U@(mu*U);a2=W@(mu*W)
        from scipy.linalg import null_space
        P=null_space(U[None,:]).T; Q=null_space(W[None,:]).T
        vals=[(E1-g*a1)/np.sqrt(b),(E2-g*a2)/np.sqrt(b)]
        gr=[-2*g*(P@(mu*U))/np.sqrt(p*b),-2*g*(Q@(mu*W))/np.sqrt(p*b)]
        xy=np.empty((n,n)); xy[0,0]=q**p
        xy[0,1:]=p**.5*q**(p-1)*(Q@U)
        xy[1:,0]=p**.5*q**(p-1)*(P@W)
        xy[1:,1:]=q**(p-1)*(P@Q.T)+(p-1)*q**(p-2)*np.outer(P@W,Q@U)
        tar1=np.r_[vals[0],gr[0]];tar2=np.r_[vals[1],gr[1]]
        joint=np.block([[np.eye(n),xy],[xy.T,np.eye(n)]])
        tar=np.r_[tar1,tar2]
        exact=(tar@tar-tar@np.linalg.solve(joint,tar))/2
        R1,R2=E1+g*a1-4*g,E2+g*a2-4*g
        t1=(U*(2-mu))@W;t2=(U*(2-mu)**2)@W
        bil=R1*R2/b*q**6+2*g*(R1+R2)/b*q**5*t1+4*g*g/(p*b)*q**5*t2+4*g*g*(p-1)/(p*b)*q**4*t1**2
        assert abs(bil-tar1@xy@tar2)<3e-14 and bil>=exact-3e-15
        print('direct pure pair q',q,'bilinear',format(bil,'.13g'),'inverse exponent',format(exact,'.13g'))
def main():
    cases=[('1.60','.40919','.99514','.10956','.40300','.0608342718573864185684975857442'),
           ('1.63','.40622','.99075','.12978','.40907','.0404512083836264174239422966891'),
           ('1.66','.41466','.99278','.10927','.39612','.0182256791117840559291471920656')]
    for Es,k,j,z,r,Jref in cases:
        E=mp.mpf(Es);params=list(map(mp.mpf,(k,j,z)))
        J,a=direct_rate(E,*params)
        assert abs(J-mp.mpf(Jref))<mp.mpf('6e-32')
        rr=6*E-4*mp.sqrt(mp.mpf('.35'))*a
        om=mp.quad(lambda t: 2/mp.pi*mp.sin(t)**2*mp.log(v) if (v:=abs(2*mp.sqrt(mp.mpf('10.4'))*mp.cos(t)-rr)) else 0,
                   ([0,mp.acos(rr/(2*mp.sqrt(mp.mpf('10.4')))),mp.pi] if rr<2*mp.sqrt(mp.mpf('10.4')) else [0,mp.pi]))
        annealed=(1-mp.log(mp.mpf('3.2')))/2+om-a*a/4-(E-mp.sqrt(mp.mpf('.35'))*a)**2/mp.mpf('.6')
        val=raw_direct(float(r)**2+0.000005,float(E),float(a))+float(2*(annealed-J))
        assert -.002 < val < -0.000001
        print(Es,'quadrature',mp.nstr(J,33),'direct covariance control',format(val,'.14g'))
    cross_test()
if __name__=='__main__':main()
