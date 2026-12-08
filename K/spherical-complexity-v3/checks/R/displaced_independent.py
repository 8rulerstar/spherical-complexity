"""Independent regression on an arbitrary probe and stable high-precision moved-mark check."""
import mpmath as mp
import numpy as np
mp.mp.dps=65

def audit():
    # Coordinates 0,1 in probe, 2 in next edge band, 3 contains displaced atom,
    # 4 is a bulk gradient direction and 5 is an additional exterior coordinate.
    p=6; b=.3
    u=np.sqrt([.003,.005,.025,.108,.06,.799])
    M=np.array([1.99999,1.9999,1.9997,1.9996,-1.7,.5])
    g=np.sqrt(.35);E=1.6;a=(u*u)@M
    A=p*b*(np.eye(6)+5*np.outer(u,u))
    root=p*(E-g*a)*u-2*g*(M-a)*u
    z=np.array([.985,-np.sqrt(1-.985**2),0,0,0,0])
    r=z@u
    assert abs(r)>1e-2
    V=np.array([1.,1.,1.,1.,0.,0.])*u
    V/=np.linalg.norm(V)
    m=(V@u)**2
    B=p*b*(r**5*np.eye(6)+5*r**4*np.outer(u,z))
    exact=B@np.linalg.solve(A,root)
    mean=r**5*(E+g*a-2*g*M[4])*u[4]+5*r**4*((E+g*a)*r-2*g*(z@(M*u)))*u[4]
    assert abs(exact[4]-mean)<2e-17
    nz=V@u; k=p*b*nz**5*V
    pre=p*b*(z@V)**5*V
    cov=(pre-B@np.linalg.solve(A,k))[4]
    corrected=-5*p*b*r**5*m**3*(1/m-1)*u[4]
    assert abs(cov-corrected)<1e-18
    assert abs(cov+.99*(-corrected))>1e-13
    E=mp.mpf('1.60');d=mp.mpf('2e-11');g=mp.sqrt(mp.mpf('.35'))
    A0=mp.mpf('3.2');B0=mp.mpf('10.4');b=mp.mpf('.3');s=mp.mpf(9)/16
    def mark_cost(a):
        y=(a-2+s)/s
        return (mp.log(B0/A0)/2+(6*E-4*g*a)**2/(4*B0)-a*a/4
                -(E-g*a)**2/(2*b)+(mp.log(1-y)+y+y*y/2)/2)
    a=mp.findroot(lambda x:mp.diff(mark_cost,x),mp.mpf('1.4735'))
    alpha=1-(2-a)/(1-(2-a)*mp.mpf(7)/9)
    # Evaluate the two full one-point contributions separately with equal entropies.
    def raw(a,moment2):
        rad=6*E-4*g*a
        return rad**2/(4*B0)-(E-g*a)**2/(2*b)-mp.mpf('.7')*(moment2-a*a)/(6*b)
    j=raw(a-alpha*d,3+alpha*((2-d)**2-4))-raw(a,3)
    assert abs(j+mp.mpf('7.18230125768990336e-13'))<mp.mpf('1e-29')
    print('Generic off-axis projected gradient covariance and mean checked; J displacement',mp.nstr(j,26))
if __name__=='__main__':audit()
