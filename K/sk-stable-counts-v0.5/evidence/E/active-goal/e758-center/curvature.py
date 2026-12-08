"""Pair gate evaluated by parity and a physical radial coordinate."""
from pathlib import Path
import json
from flint import arb as R,arb_series as Series,ctx
ctx.prec=130;ctx.cap=8
root=Path(__file__).absolute().parent.parent
cfg=json.loads((root/'second-tail/example758.json').read_text())
m=R(cfg['mean']);v=R(cfg['variance'][0]).union(R(cfg['variance'][1]))
r=v.sqrt();a=R(cfg['rayleigh']);tau=R(cfg['bond'])

def gate(q,x,y,m=m,v=v,a=a,tau=tau):
    lam=a*(2/tau-1)/2
    eta=(1-1/tau)/2
    t=1+q
    w=v.sqrt()
    n=x*x/t
    Rr=1+y-n
    D=w*x/t
    diagonal=n*(m+D)+2*D*Rr
    length=(m*x+w*(1+y))**2/t+D*D*Rr
    return (lam*diagonal+eta*length-(1-2*eta*Rr).log()/2
            +(Rr*(lam+2*eta*D))**2/(1-4*eta*Rr))
def directional(z,x,y,m=m,v=v,a=a,tau=tau):
    h=Series([R(0),R(1)],prec=3)
    u=gate(h*z,h*x,h*y,m,v,a,tau)
    return (-v*z*z+m*v.sqrt()*z*x+v*z*y+(v/2-1)*x*x-y*y/2+2*u[2])
def quadratic(m=m,v=v,a=a,tau=tau):
    # F2=-k*x²-2b*x*y-h*y²+z*(d*x+e*y)+c*z².
    q0=directional(1,0,0,m,v,a,tau)
    k=-directional(0,1,0,m,v,a,tau);h=-directional(0,0,1,m,v,a,tau)
    b=-(directional(0,1,1,m,v,a,tau)+k+h)/2
    d=directional(1,1,0,m,v,a,tau)-q0+k
    e=directional(1,0,1,m,v,a,tau)-q0+h
    assert k>0 and k*h-b*b>0
    hr=h-b*b/k;de=e-b*d/k
    coef=q0+d*d/(4*k)+de*de/(4*hr)
    return k,b,h,d,e,q0,coef
def minus_squares(z,x,y,params):
    k,b,h,d,e,q0,coef=params
    hr=h-b*b/k
    de=e-b*d/k
    return -k*(x+b*y/k-d*z/(2*k))**2-hr*(y-de*z/(2*hr))**2+coef*z*z
if __name__=='__main__':
    for bond in (tau,R(1),R('1.015')):
        p=quadratic(tau=bond)
        # Compare the differentiated analytic channel to the closed determinant.
        k,b,h,d,e,q0,coef=p
        edge=bond*v*(v-(2-m)*(2-a-bond))*((2+m)*(2+a-bond)-v)/(8*(2-bond))
        diag=edge/(k*h-b*b)
        assert coef.overlaps(diag)
        print('bond',bond,'central curvature and principal data',*p,flush=True)
    assert R('-.001837439')<quadratic()[-1]<R('-.001837438')
    assert quadratic(tau=R('1.015'))[-1]>R('.00287')
