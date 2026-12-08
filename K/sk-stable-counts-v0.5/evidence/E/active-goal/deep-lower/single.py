"""Directed compact-support one-body integrals and central curvature."""
from flint import arb as A, acb as Z,ctx
from math import comb
ctx.prec=150
e,b,L=A('.755'),A('.055'),A('8.5')
m=2*e;g=A('-.131386205766');k=A('.076');p=A('-.0142');a=A('-.139')
def power(x,l):
    t=(x-m)/A('.7')
    return -(x-e)**2/2+l*t+g*t**2+k*t**3+p*t**4
def moments(l,n,j):
    quad=[A.legendre_p_root(n,i,weight=True) for i in range(n)]
    w=(L-b)/j;R=A('.35')
    out=[A(0) for i in range(5)]
    for h in range(j):
        mid=b+(h+A('.5'))*w
        z=Z(mid+A(0,(w/2+R).upper()),A(0,R.upper()))
        sup=power(z,l).real.exp().upper()*(1+abs((z-m)/A('.7')).upper())**4
        err=w*sup*(w/R)**(2*n)/((2*n+1)*comb(2*n,n)**2)
        for f in range(5):out[f]+=A(0,err.upper())
        for pt,wt in quad:
            x=mid+pt*w/2;t=(x-m)/A('.7')
            y=power(x,l).exp()*wt*w/2
            for i in range(5):
                out[i]+=y
                y*=t
    return out

def run(n,j):
    lo=A('.26290415929040');hi=A('.26290415929046')
    assert moments(lo,n,j)[1]<0<moments(hi,n,j)[1]
    M=moments(lo.union(hi),n,j)
    T=[x/M[0] for x in M]
    v=A('.49')*T[2]
    J=A(2).log()-e**2/2+(M[0]/(2*A.pi()).sqrt()).log()-g*T[2]-k*T[3]-p*T[4]-a*a/4
    K=A(1)-v/2-a*m+a*a;H=(1-a*a)/2;B=-a*v.sqrt()
    det=K*H-B*B;D=v.sqrt()*(m-2*a);F=v
    coeff=-v+(H*D**2-2*B*D*F+K*F**2)/(4*det)
    assert K>0 and det>0 and coeff<A('-.007')
    F4=T[4]/T[2]**2
    low=(1-A('.12')**2)**2
    # Divide by S only after dropping nonpositive terms. S<=2 by Cauchy-Schwarz.
    # At q=0, |C|<=1-A^2 and a*m<0.
    aa=A('.5')-v/2-a*m/2
    cc=1/(4*(1+F4))-a*a/(2*low)
    ac=2*abs(a)*v.sqrt()/low
    assert aa>0 and cc>0 and 4*aa*cc-ac**2>A('.002')
    assert (1-v/2)*A('.12')**2>a*a/2
    print('fourth moment',F4,'global-q=0 determinant margin',4*aa*cc-ac**2)
    assert A('.00148055')<J<A('.00148056')
    # Remove the Rayleigh gate and recompute the curvature using the same v.
    wrong=-v+(m*m*v/(1-v/2)+2*v*v)/4
    assert wrong>A('.02')
    print(f'n={n} bins={j} variance={v} J={J} central={coeff} no_spectral_gate={wrong}')
if __name__=='__main__':
    run(16,48);run(20,37)
