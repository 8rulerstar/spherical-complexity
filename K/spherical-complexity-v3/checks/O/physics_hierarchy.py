"""KDK finite-step zero-field saddle, normalized covariance f=.7q^2+.3q^6.
The auxiliary matrices are eliminated at fixed overlap hierarchy. No code or data from other scripts.
"""
import numpy as np

A, B = 3.2, 10.4


def f(x):
    return .7*x*x+.3*x**6


def fp(x):
    return 1.4*x+1.8*x**5


def fpp(x):
    return 1.4+9*x**4


def log_inc(x, d):
    if abs(x*d) < .125:
        # Dividing complex log1p by a tiny breakpoint can magnify the
        # roundoff in its real part in a breakpoint derivative.
        z=-x*d
        poly=1/22
        for k in range(21,0,-1):
            poly=1/k+z*poly
        return d*poly
    return np.log1p(x*d)/x


def action(E, q_values, breaks, grad_out=False):
    """Optimize all conjugates and the radial mark at fixed hierarchy."""
    q = np.r_[0., q_values]
    limits = np.r_[0., breaks, 1.]
    k = len(q)-1
    mass = np.diff(limits)
    dtype = np.result_type(q,limits)
    # Quadratic form on (beta, rd, r1, ..., rk). r0=0.
    K = np.zeros((k+2,k+2),dtype=dtype)
    K[0,0] = 1-np.dot(mass,f(q))
    K[0,1] = K[1,0] = A
    K[1,1] = B
    inds = np.arange(k)+2
    K[0,inds] = K[inds,0] = -mass[1:]*fp(q[1:])
    K[inds,inds] = -mass[1:]*fpp(q[1:])
    # The last hierarchical eigenvalues plus their divided differences give
    # normalized logdet(C/F') and Tr[R^2 F'/C]. This stays stable for small breakpoints.
    lam = 1-q[-1]
    flam = A-fp(q[-1])
    ld = np.log(lam/flam)
    row = np.zeros(k+1,dtype=dtype)
    row[0] = 1
    if k:
        row[-1] = -1
    diag = (flam/lam)*np.outer(row,row)
    for j in range(k,0,-1):
        x = limits[j]
        dq = q[j]-q[j-1]
        df = fp(q[j])-fp(q[j-1])
        dr = np.zeros(k+1,dtype=dtype)
        dr[j] = 1
        if j>1:
            dr[j-1] = -1
        ld += log_inc(x,dq/lam)-log_inc(x,df/flam)
        left = lam+x*dq
        fleft = flam+x*df
        diff = (df*lam-dq*flam)/(lam*left)
        diag += diff*np.outer(row,row)+(fleft/left)*(
            np.outer(row,dr)+np.outer(dr,row)+x*np.outer(dr,dr))
        row += x*dr
        lam,flam = left,fleft
    K[1:,1:] += diag
    t = np.linalg.inv(K)
    u, v = t[0,1]*E,t[1,1]
    mu = -u/(v-1/(2*B))
    if mu.real <= 2*np.sqrt(B):
        omega=.5*(np.log(B)-1)+mu**2/(4*B)
    else:
        discr = np.sqrt(u*u+4*v*(1-v*B))
        roots = ((u+discr)/(2*(1-v*B)), (u-discr)/(2*(1-v*B)))
        resp = next(r for r in roots if r.real>0 and r.real<=1/np.sqrt(B)+1e-9)
        mu=1/resp+B*resp
        omega=B*resp**2/2-np.log(resp)
    val = omega+.5*(1+ld-t[0,0]*E**2-2*t[1,0]*mu*E-t[1,1]*mu**2)
    if grad_out:
        return val,mu,t[:,0]*E+t[:,1]*mu
    return val


def derivatives(E, z):
    z=np.array(z,dtype=complex)
    k=z.size//2
    val=action(E,z[:k],z[k:]).real
    grad=np.array([action(E,(z+1j*1e-15*w)[:k],(z+1j*1e-15*w)[k:]).imag/1e-15
                   for w in np.eye(z.size)])
    return val,grad


if __name__=='__main__':
    from scipy.optimize import root
    from physics_onset import mp,value
    mp.dps=60
    for energy,q,m in [('1.60',.1086,.002),('1.63',.1734,.0116),('1.66',.233,.035)]:
        E=float(energy)
        result=root(lambda z: derivatives(E,z)[1]*[1,100],[q,m],tol=2e-8)
        q,m=result.x
        assert 0<q<1 and 0<m<1 and np.max(abs(derivatives(E,result.x)[1]))<2e-10
        scipy_value=action(E,[q],[m])
        mp_value=value(mp.mpf(energy),mp.mpf(str(q)),mp.mpf(str(m)))
        assert abs(scipy_value-float(mp_value))<2e-13
        print(f'{energy}: one-step saddle {scipy_value:.13f}, reference crosscheck passed.')

