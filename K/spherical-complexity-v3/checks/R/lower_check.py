"""Independent numerical checks using the replica-exchange even sector and direct quadrature."""
import mpmath as mp
mp.mp.dps=62
D=mp.mpf
g=mp.sqrt(D('.35'));b=D('.3');h=4*g;B=D('10.4');s=D(9)/16
def score(E,a):
    t=(a-2+s)/s
    return -h*(6*E-h*a)/(2*B)-a/2+g*(E-g*a)/b-t*t/(2*s*(1-t))
def consistency(E,q,T,angle,freeze=False):
    a=mp.findroot(lambda a:score(E,a),D('1.49'))
    d=2-a;k=7*d/9;m=1-d/(1-k)
    theta=2*mp.asin(T/2)
    def moment(i):
        def f(th):
            y=4*mp.sin(th/2)**2
            if i==-1:return 2*mp.sin(th)**2/mp.pi
            return 2*d*(2-y)**i*mp.cos(th/2)**2/(mp.pi*((1-k)**2+k*y))
        return mp.quad(f,[0,theta])
    cov=[angle*moment(i) for i in range(3)]
    r=(q-cov[0])/m
    u=mp.matrix(6,1); Mu=mp.matrix(6,1);z=mp.matrix(6,1)
    for j,sign in enumerate([1,-1]):
        z[j]=mp.sqrt((1+sign*r)/2)
        u[j]=mp.sqrt(m)*z[j];Mu[j]=2*u[j]
        u[2+j]=mp.sqrt((1-m+sign*cov[0])/2)
        Mu[2+j]=((1-m)*(1+k)+sign*cov[1])/(2*u[2+j])
        Mu[4+j]=mp.sqrt(((1-m)*((1+k)**2+1-k)+sign*cov[2])/2-Mu[2+j]**2)
    swap=mp.diag([1,-1,1,-1,1,-1])
    B0=mp.eye(6)+5*u*u.T
    v=swap*u
    even=B0+q**5*swap+5*q**4*v*v.T
    target=(6*(E-g*a)*u-2*g*(Mu-a*u))/mp.sqrt(6*b)
    if freeze:
        P=mp.diag([1,1,0,0,0,0])
        pu=P*u
        pv=P*v
        x=mp.fdot(pu,pv)
        self_removed=m**5*P+5*m**4*pu*pu.T
        B0-=self_removed
        even-=self_removed+x**5*P*swap+5*x**4*pv*pv.T
        delta=mp.lu_solve(B0,target)-mp.lu_solve(even,target)
        return mp.fdot(target,delta)-mp.log1p(-q**10)/2+moment(-1)*mp.log1p(-angle**2)/2
    d1=mp.lu_solve(B0,target)
    dplus=mp.lu_solve(even,target)
    base=mp.fdot(target,d1-dplus)-mp.log1p(-q**10)/2
    j=mp.sqrt(6)*mp.fdot(z,u)**5*z
    jplus=j+mp.sqrt(6)*mp.fdot(z,v)**5*(swap*z)
    cost1=mp.fdot(d1,j)**2/(2*(1-mp.fdot(j,mp.lu_solve(B0,j))))
    cost2=mp.fdot(dplus,jplus)**2/(1+r**6-mp.fdot(jplus,mp.lu_solve(even,jplus)))
    return base+2*cost1-cost2+moment(-1)*mp.log1p(-angle**2)/2
if __name__=='__main__':
    for E,q,T,val0,val1 in [('1.60','.08','.0014','-8.443005241081e-12','4.624698179026e-10'),
                              ('1.63','.13','.0061','-1.498803921463e-9','3.915398326754e-8'),
                              ('1.66','.16','.0121','-1.542603307483e-8','3.220019491508e-7')]:
        for width,expect in [('0',val0),(T,val1)]:
            obs=consistency(D(E),D(q),D(width),D('.73'))
            assert mp.almosteq(obs,D(expect),abs_eps=abs(D(expect))*D('1e-12'))
            print(E,q,width,mp.nstr(obs,19))
    for E,q,T,expected in [('1.60','.08','.0014','4.62469817893586e-10'),
                           ('1.63','.13','.0061','3.91539830754272e-8'),
                           ('1.66','.16','.0121','3.22001917609915e-7')]:
        y=consistency(D(E),D(q),D(T),D('.73'),True)
        assert mp.almosteq(y,D(expected),abs_eps=abs(D(expected))*D('1e-13'))
        print(E,q,'full frozen',mp.nstr(y,19))
    # The optimizing script used direct numerical maxima. Re-evaluate the uniform
    # barrier with the closed series replaced by a quadrature after y=l/s^2.
    import lower_search as trial
    z=.995
    coef=float(mp.quad(lambda t:2*(-mp.log1p(-D('.995')*t*t)-D('.995')*t*t)/t**4,[0,1]))
    trial.band_series=lambda _:coef
    for E,eps,ell,q,margin in [(1.60,9e-8,.000013,.080,1e-9),
                               (1.63,1.6e-6,.00013,.130,3.9e-8),
                               (1.66,1e-5,.0005,.160,1.1e-7)]:
        nums=[trial.data(E,eps,ell,z,q,(j/50,(j+1)/50))[0] for j in range(-50,50)]
        assert min(nums)>margin and min(nums)<2*margin
        print(E,'independent moment minimization',format(min(nums),'.15g'))
