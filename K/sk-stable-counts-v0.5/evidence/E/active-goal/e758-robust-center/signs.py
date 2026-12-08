"""Both overlap signs, 32 curvature slabs, and finite altered-bond primal controls."""
from math import factorial
from flint import arb as I
from curvature import m,v,r,a,tau,quadratic
import rows


def opt_dir(bond):
    k,b,h,d,e,*_=quadratic(m=I('1.5158'),tau=bond)
    Y=(e-b*d/k)/(2*(h-b*b/k));X=d/(2*k)-b*Y/k
    return I(f'{float(X.mid()):.9f}'),I(f'{float(Y.mid()):.9f}')


def witness(mean,q,bond,X,Y,c):
    # Fixed compact row product perturbation, with matching sector masses and full marginals.
    x=q*X;y=q*Y; Q=1-q*q;M=max(abs((rows.single.L-m)/r),abs((rows.single.b-m)/r)).upper()
    pm=2*abs(x)*M+abs(y)*M*M
    moments=[0,0]+[factorial(j)*sum(C*x**i*y**(j-i) for i,C in enumerate(c[j])) for j in (2,3,4)]
    D=I(0)
    for s in (1,-1):
        fac=(s-q)/Q; f=(1+s*q)/2; h=abs(fac)*pm
        assert h<I('.04')
        D+=f*(fac**2*moments[2]/2-fac**3*moments[3]/6+fac**4*moments[4]/12
              +fac**2*moments[2]*h**3/(20*(1-h)))
    # Choose free cross-frame values from the central canonical means, imposing all
    # physical Rayleigh, radial and symmetry equations exactly in the evaluation.
    eta=(1-1/bond)/2;lam=a*(2/bond-1)/2
    E={};d=((mean-a)*x+r*(y-q))/bond.sqrt()
    for s in (1,-1):
        qs=1+s*q; al2=x*x/qs; ds=s*r*x/qs; R=1+s*y-al2
        A=al2*(mean+ds)+2*ds*R
        H=2*R*(lam+2*eta*ds)/(1-4*eta*R);S=1/(1-2*eta*R)
        E[s]=(qs,R,A,H,S)
    k=((E[1][2]+E[1][1]*E[1][3]-E[-1][2]-E[-1][1]*E[-1][3])/2-r*x-a*y)/bond.sqrt()
    proj={s:(d*d/E[s][0]+(s*k-x*d/E[s][0])**2/E[s][1]) for s in (1,-1)}
    ell=(proj[1]-proj[-1]+(E[1][1]*E[1][4]-E[-1][1]*E[-1][4])/bond)/2
    Iraw=I(0)
    for s in (1,-1):
        qs,R,A,_,_=E[s]; T=1+s*ell-proj[s]; S=bond*T/R
        L=(a+s*(r*x+a*y+bond.sqrt()*k)-A)/R
        assert S>0
        Iraw+=L**2/4+(S-1-S.log())/2
    sign_entropy=-sum(z*z.log() for z in ((1+q)/2,(1-q)/2))-I(2).log()
    base=sign_entropy-Q.log()/2+(-v*q*q+mean*r*q*x+v*q*y)/Q+v*(1+q*q)*x*x/(2*Q**2)
    return base+a*a/2+bond-1-bond.log()-Iraw-D


def run():
    mu=rows.moments(4); coeff=rows.coeffs(mu,4);start=I('1.5156');N=32
    for index,t in enumerate((tau,I(1),I('1.015'))):
        lower=upper=None
        for j in range(N):
            lo=start+(m-start)*j/N;hi=start+(m-start)*(j+1)/N; mean=lo.union(hi)
            k,b,h,*_=quadratic(m=mean,tau=t)
            c=t*v*(v-(2-mean)*(2-a-t))*((2+mean)*(2+a-t)-v)/(8*(2-t)*(k*h-b*b))
            lower=c.lower() if lower is None else min(lower,c.lower()); upper=c.upper() if upper is None else max(upper,c.upper())
        print('bond',t,'signed curvature extrema enclosures',lower,upper)
        if index==0:
            assert lower>I('-.000679766') and upper<I('-.0005173801')
        else:
            assert lower>I('.00758');X,Y=opt_dir(t)
            for q in (I('-.001'),I('.001')):
                floor=None
                for j in range(N):
                    mean=(start+(m-start)*j/N).union(start+(m-start)*(j+1)/N)
                    z=witness(mean,q,t,X,Y,coeff).lower();floor=z if floor is None else min(floor,z)
                print('altered actual feasible excess lower',q,floor,'x/q',X,'y/q',Y)
                assert floor>I('5e-9')

if __name__=='__main__':run()
