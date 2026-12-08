"""High-precision direct integration of the regularized angular law."""
from mpmath import mp

mp.dps=75
M=mp.mpf
b=M('.3')
c=1-b
p=6
g=mp.sqrt(c/2)
h=(p-2)*g
A=2*c+p*b
B=2*c+p*(p-1)*b
s=p*b/A
critical=2-s
slope=(2*g*B-p*b*h)/(B-b*h*h)
def omega(x):
    if abs(x)<=2:
        return x*x/4-M('.5')
    z=2/(abs(x)+mp.sqrt(x*x-4))
    return z*z/2-mp.log(z)
def check(e0,S,maximum,kappa,delta):
    e=e0+delta;m=critical+S*delta
    d=2-m;t=s/d-1;k=m-1-t;alpha=t/(1-k)
    ell=kappa*t*t
    theta=2*mp.asin(mp.sqrt(ell)/2)
    bin_mass=(theta-mp.sin(theta)*mp.cos(theta))/mp.pi
    # x=2 cos(q), original continuous density times the semicircle angle measure
    def background(q):
        return 2*d/mp.pi*mp.cos(q/2)**2/((1-k)**2+4*k*mp.sin(q/2)**2)
    def rho(q):
        return 2*mp.sin(q)**2/mp.pi
    moment=lambda j:mp.quad(lambda q:background(q)*(2*mp.cos(q))**j,[0,theta,mp.pi])+alpha/bin_mass*mp.quad(lambda q:rho(q)*(2*mp.cos(q))**j,[0,theta])
    assert abs(moment(0)-1)<M('1e-53')
    mean=moment(1);var=moment(2)-mean*mean
    def log_integrand(q,add):
        if q==0:return 0
        div=4*mp.sin(q/2)**2*((1-k)**2+4*k*mp.sin(q/2)**2)
        return rho(q)*(mp.log(d)-mp.log(div)+mp.log1p(add*div/d))
    entropy=(mp.quad(lambda x:log_integrand(x,alpha/bin_mass),[0,theta])+mp.quad(lambda x:log_integrand(x,0),[theta,mp.pi]))/2
    J=(1+mp.log(B/(p*b)))/2+omega((p*e-h*mean)/mp.sqrt(B))-(e-g*mean)**2/(2*b)-c*var/(p*b)+entropy
    F=(1+mp.log(B/A))/2+omega((p*e-h*m)/mp.sqrt(B))-m*m/4-(e-g*m)**2/(2*b)
    right=(S/s)**3/6
    loss=(F-J)/delta**3
    if maximum:assert p*e-h*mean>2*mp.sqrt(B)
    return loss,right
if __name__=='__main__':
    for mx,et,S in [(False,critical/slope,slope),(True,(2*mp.sqrt(B)+h*critical)/p,p/h)]:
        ratios=[]
        for kap in ['.1','.01','.001']:
            val,co=check(et,S,mx,M(kap),M('1e-8'));ratios.append(val)
            print('maximum',mx,'kappa',kap,'finite-delta loss',mp.nstr(val,22),'limiting coefficient',mp.nstr(co,22))
        assert abs(ratios[-1]-co)<abs(ratios[0]-co)
        assert abs(ratios[-1]-co)<M('.03')*co
        assert abs(ratios[-1]-2*co)>M('.9')*co
