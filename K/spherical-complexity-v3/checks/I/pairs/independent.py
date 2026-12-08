"""Numerical cross-check from derivatives of the covariance in angular coordinates."""
import mpmath as mp
from certify import excess_over_square, one, R, PARAMETERS
mp.mp.dps=42
M=mp.mpf
weights=[M('.7'),M('.3')]
degrees=(2,6)
A=sum(k*c for k,c in zip(degrees,weights))
B=sum(k*(k-1)*c for k,c in zip(degrees,weights))
g=mp.sqrt(weights[0]/2)

def independent_rate(q,E,a):
    theta=mp.acos(q)
    # theta is the separation and the second tangent is oppositely oriented.
    mean=mp.matrix([g*a,E-g*a]*2+[0,0])
    K=mp.matrix(6,6)
    for i,(k,c) in enumerate(zip(degrees,weights)):
        corr=lambda x:c*mp.cos(x)**k
        for j in (0,1):
            K[2*j+i,2*j+i]=c
            K[2*j+i,2*(1-j)+i]=corr(theta)
            K[2*j+i,5-j]=K[5-j,2*j+i]=-mp.diff(corr,theta,1)
        K[4,5]+=mp.diff(corr,theta,2)
    K[4,4]=K[5,5]=A
    K[5,4]=K[4,5]
    x=mp.lu_solve(K,mean)
    common=mp.diff(lambda h:sum(c*(q+h)**k for k,c in zip(degrees,weights)),0)
    log_volume=mp.log(mp.sin(theta))
    log_grad=mp.log(A)-mp.log(A*A-common*common)/2
    return log_volume+log_grad+mean[0]**2/weights[0]+mean[1]**2/weights[1]-(mean.T*x)[0]/2

if __name__=='__main__':
    Et=M('1.55794243867969930868868611755')
    marks=[(M(e),M(a)) for e,a in PARAMETERS]+[(Et,M(23)/16),(M('1.66'),M(23)/16)]
    for E,a in marks:
        errors=[]
        for q in [M(i)/64 for i in range(1,64)]+[M('.9999999'),M('.0000001')]:
            val=independent_rate(q,E,a)
            qr=R(str(q));ast=qr**2*excess_over_square(qr**2,R(str(E)),R(str(a)))
            error=abs(val-M(ast.mid().str(29,radius=False)))
            assert error<M('2e-28')
            errors.append(error)
        print('E',mp.nstr(E,20),'a',mp.nstr(a,8),'independent full six-dimensional angular Hessian and two gradient jets; max difference',mp.nstr(max(errors),7))
    for e,a in PARAMETERS:
        E=M(e);mark=M(a);shift=6*E-4*g*mark
        integrand=lambda ang:(2/mp.pi)*mp.sin(ang)**2*mp.log(abs(mp.sqrt(B)*2*mp.cos(ang)-shift))
        val=(1-mp.log(A))/2-mark**2/4-(E-g*mark)**2/(2*weights[1])+mp.quad(integrand,[0,mp.pi/2,mp.pi])
        directed=one(R(e),R(a))[1]
        assert abs(val-M(directed.mid().str(35,radius=False)))<M('2e-33')
        print('one-point integral',e,mp.nstr(val,31))
