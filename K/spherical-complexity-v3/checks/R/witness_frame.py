"""Independent mpmath regression in physical coordinates; no P/Q implementations."""
import mpmath as mp
mp.mp.dps=85
m=mp.mpf
b=m('.3'); g=mp.sqrt(m('.35')); p=6; E=m('1.60'); kap=m('1.00166')
a=mp.findroot(lambda a: -4*g*(6*E-4*g*a)/(2*m('10.4'))-a/2+g*(E-g*a)/b-
                ((a-m('1.4375'))/m('.5625'))**2/(2*(2-a)),(m('1.473'),m('1.474')))
d=2-a; K=7*d/9; alpha=1-d/(1-K); R=E+g*a-4*g
D=lambda z:1-6*z**5+5*z**6
q0=(1-K)**2/d
dens=lambda t:mp.sqrt(4-t*t)/(mp.pi*(q0+7*t*t/9))
def profile(t):
    return alpha+mp.quad(dens,[0,t]), mp.quad(lambda z:z*z*dens(z),[0,t])
def shift(z,j):
    H=R*alpha**6*D(z)/(z**3*D(alpha))
    mu=R*z**3+2*g*j*z*z
    return -min(mu,kap*H)
def start(probe=0):
    def crossing(t):
        mass,j=profile(t)
        return (R*mass**3+2*g*j*mass**2)*mass**3*D(alpha)/(R*alpha**6*D(mass))-kap
    cap=mp.findroot(crossing,(0,m('.0002')))
    ts=sorted(set([0,probe,cap/3,cap,m('.001'),m('.01'),m('.03')]))
    marks=[profile(t) for t in ts]
    masses=[alpha]+[marks[i][0]-marks[i-1][0] for i in range(1,len(marks))]
    xs=[2]+[2-(marks[i][1]-marks[i-1][1])/masses[i] for i in range(1,len(marks))]
    edges=[(m('-1.8'),m('-1.5')),(m('-.3'),0)]
    def rho(x):return mp.sqrt(4-x*x)/(2*mp.pi)
    def f(x):return d/((2-x)*(1+K*K-K*x))
    bins=[]
    for lo,hi in edges:
        n,w,t,z=[mp.quad(spec,[lo,hi]) for spec in (rho,lambda x:rho(x)*f(x),
                        lambda x:x*rho(x)*f(x),lambda x:x*x*rho(x)*f(x))]
        bins.append((n,w,t,z))
        masses.append(w);xs.append(t/w)
    remaining=1-sum(masses)
    xs.append((a-sum(x*v for x,v in zip(xs,masses)))/remaining);masses.append(remaining)
    u=mp.matrix([mp.sqrt(z) for z in masses]+[0,0])
    xs+= [-1.6,-.12]; size=len(xs)
    def eye(i): return mp.eye(size)[:,i]
    dirs=[mp.matrix([u[i]/mp.sqrt(meas) if i<=k else m(0) for i in range(size)]) for k,(meas,_) in enumerate(marks)]
    idx=ts.index(probe)
    z0=dirs[idx]
    nprobe=marks[idx][0]
    dot=mp.fdot
    def vv(u,v):return b*dot(u,v)**6
    def gv(u,h,v):return p*b*dot(u,v)**5*dot(h,v)
    def gg(u,h,v,k):
        x=dot(u,v)
        return p*b*(x**5*dot(h,k)+5*x**4*dot(h,v)*dot(k,u))
    roots=mp.matrix(size,size);zs=mp.matrix(len(dirs));cross=mp.matrix(size,len(dirs))
    hroot=mp.matrix([(6*(E-g*a)-2*g*(x-a))*u[i] for i,x in enumerate(xs)])
    for i in range(size):
        for j in range(size): roots[i,j]=gg(u,eye(i),u,eye(j))
        for j,z in enumerate(dirs): cross[i,j]=gv(u,eye(i),z)
    for i,z in enumerate(dirs):
        for j,v in enumerate(dirs): zs[i,j]=vv(z,v)
    post=zs-cross.T*mp.inverse(roots)*cross
    w=mp.lu_solve(post,mp.matrix([shift(*v) for v in marks]))
    entropy=dot(w,post*w)/2
    cb=6*R+4*g; cs=[]; extra=0
    for i,(n,f0,f1,f2) in enumerate(bins,start=len(marks)):
        axis=eye(i)
        rr=mp.matrix([[gg(z0,axis,u,eye(j)) for j in range(size)]])
        rz=mp.matrix([[gv(z0,axis,z) for z in dirs]])
        mean=(rr*mp.lu_solve(roots,hroot)+(rz-rr*mp.inverse(roots)*cross)*w)[0]
        C=mean/(nprobe**m('2.5')*u[i])+2*g*xs[i]
        cs.append(C)
        delta=nprobe**5*(f0*C**2-4*g*f1*C+4*g*g*f2-p*b*n)
        eps=delta/(p*b*(1-nprobe**5)*n)
        extra+=n*(-eps-mp.log1p(-eps))/2
        assert abs(C-cb)<m('.000043')
        assert abs(p*b*(1-nprobe**5)*n*(1-eps)+nprobe**5*(f0*C**2-4*g*f1*C+4*g*g*f2)-p*b*n)<m('1e-55')
    assert abs(cs[0]-cs[1])<m('1e-45')
    wdir=eye(size-1)
    wt=mp.matrix([[gg(z0,wdir,u,eye(j)) for j in range(size)]])
    wt_z=mp.matrix([[gv(z0,wdir,z) for z in dirs]])
    cov=wt_z-wt*mp.inverse(roots)*cross
    l=(mp.matrix([[gg(z0,wdir,z0,wdir)]])-wt*mp.inverse(roots)*wt.T)[0]
    assert max(map(abs,cov))<m('1e-50') and abs(l-p*b*(1-nprobe**5))<m('1e-50')
    assert extra<m('8.57e-14') and entropy+extra<m('3.0107991e-8')
    print('Direct conditioned physical frame:',len(dirs),'scalar measurements and two bulk gradient gates at width',mp.nstr(probe**2,8))
    print('C shift',mp.nstr(cs[0]-cb,15),'cost from full finite covariance',mp.nstr(entropy,18),
          'variance-adjustment cost',mp.nstr(extra,18),'transverse variance',mp.nstr(l,16))
if __name__=='__main__':
    start()
    start(m('1e-15'))
