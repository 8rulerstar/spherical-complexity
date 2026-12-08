"""Complete squares in the homogeneous q=0 form, then enclose the exact remainder."""
from central import v,r,R
def centered(s,z,x,y,err,a,m):
    u=s**2; zz=z**2; xx=x**2; Q=1-u*zz
    k0=1-v/2-a*m+a**2
    b=-a*r; h=(1-a**2)/2
    d=r*(m-2*a); hr=h-b**2/k0; dy=v-b*d/k0
    # m is itself a closed interval on the translated problem. A monotone parameter
    # bound on the scalar coefficient is preferable to a wide expansion.
    def coefficient(m):
        k0=1-v/2-a*m+a**2
        d=r*(m-2*a);hr=h-b**2/k0;dy=v-b*d/k0
        return -v+d**2/(4*k0)+dy**2/(4*hr)
    # The quadratic is affine in m before optimizing x and y. Its optimized
    # q=1 coefficient is therefore convex in m; both endpoints suffice.
    c=coefficient(m.lower()).max(coefficient(m.upper()))
    base=-k0*(x+b*y/k0-d*z/(2*k0))**2-hr*(y-dy*z/(2*hr))**2+c*zz
    k=xx/Q; dk=xx*zz/Q; bw=y+u*z*k
    E=-2*k+u*k**2+bw**2;N=m*k+2*r*x*(bw-z)/Q
    E0=-2*xx+y**2;N0=m*xx+2*r*x*(y-z)
    dE=-2*dk+k**2+2*y*z*k+u*zz*k**2
    dN=m*dk+2*r*x*((y-z)*zz+z*k)/Q
    remG=(a**2*dE+2*a*dN-N**2-(a**2*E0+2*a*N0)*E)/(2*(1+u*E))
    T=-v*zz+m*r*z*x+v*z*y
    rest=z**4/(6*Q)+T*zz/Q+v*xx*zz*(3-u*zz)/(2*Q**2)
    return base+u*(rest+remG+err[0]+z*err[1])
