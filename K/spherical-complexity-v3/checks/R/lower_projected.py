"""Single overlap under a pure projected-value gate, using ambient Gaussian jets."""
from flint import arb, arb_mat, acb, ctx
from lower_barrier import Z, g, b, rows, score
ctx.prec=195
def dot(u,v):
    return (u.transpose()*v)[0,0]
def join(A,B,C,D):
    return arb_mat([[A[i,j] if j<A.ncols() else B[i,j-A.ncols()]
                   for j in range(A.ncols()+B.ncols())] if i<A.nrows()
                   else [C[i-A.nrows(),j] if j<A.ncols() else D[i-A.nrows(),j-A.ncols()]
                   for j in range(A.ncols()+B.ncols())] for i in range(A.nrows()+C.nrows())])
def calculation(E,q,a,cap=None,angle=None,full_freeze=False):
    eye=arb_mat([[int(i==j) for j in range(6)] for i in range(6)])
    axis=[arb_mat([[int(i==j)] for i in range(6)]) for j in range(6)]
    k=7*(2-a)/9
    m=1-(2-a)/(1-k)
    if cap is None:
        cap=arb(0)
        angle=arb(0)
    d=1-m
    def integral(i):
        if cap.is_zero():
            return arb(0)
        def integrand(t,analytic):
            root=(4-t*t).sqrt(analytic=analytic)/arb.pi()
            if i==-1:
                return t*t*root
            return (2-t*t)**i*d*(1-k)*root/((1-k)**2+k*t*t)
        z=acb.integral(integrand,0,cap)
        assert z.is_finite() and z.imag.contains(0) and z.real.rad()<Z('1e-35')
        return z.real
    U,V,W=[angle*integral(i) for i in range(3)]
    angular_cost=-integral(-1)*(-(angle**2)).log1p()/2
    ap=((d+U)/2).sqrt()
    am=((d-U)/2).sqrt()
    hp=(d*(1+k)+V)/(2*ap)
    hm=(d*(1+k)-V)/(2*am)
    total=d*((1+k)**2+1-k)
    gp=((total+W)/2-hp*hp).sqrt()
    gm=((total-W)/2-hm*hm).sqrt()
    r=(q-U)/m
    assert 0<r and r<Z('.8') and m<Z('.23')
    # Lower GOE covariance fraction conditional also on both projected values.
    op=q**6+2*arb(6).sqrt()*q**5+5*q**4+q**5
    hh=(15*q**8+90*((2*q**3+q**4)/3)**2).sqrt()
    rr=(2*(m**6+6*m**5)).sqrt()
    scalar_min=1-r**6-2*rr**2/(1-op)
    hscalar=arb(15).sqrt()*m**2+hh*rr/(1-op)
    floor=1-hh**2/(1-op)-2*hscalar**2/scalar_min
    af=arb(15).sqrt()*m**2
    full_hess_fraction=1-af**2-(hh+af*rr)**2/(1-op-rr**2)
    assert full_hess_fraction>Z('.9')
    assert scalar_min>Z('.7') and floor>Z('.8')
    z=axis[0]
    w=z*r+axis[1]*(1-r*r).sqrt()
    def root(X,s):
        u=X*m.sqrt()+axis[2]*ap+axis[3]*(s*am)
        Mu=X*(2*m.sqrt())+axis[2]*hp+axis[3]*(s*hm)+axis[4]*gp+axis[5]*(s*gm)
        assert dot(u,Mu).contains(a)
        B=eye+u*u.transpose()*5
        t=(u*(6*(E-g*a))-(Mu-u*a)*(2*g))*(1/(6*b).sqrt())
        return u,B,t
    u,B1,t1=root(z,1)
    v,B2,t2=root(w,-1)
    assert dot(u,v).contains(q)
    C=eye*q**5+v*u.transpose()*(5*q**4)
    full=join(B1,C,C.transpose(),B2)
    T=arb_mat([[v] for v in t1.entries()+t2.entries()])
    if full_freeze:
        V=axis[0]*axis[0].transpose()+axis[1]*axis[1].transpose()
        uv=V*u; vv=V*v; x=dot(uv,vv)
        Bf1=B1-V*m**5-uv*uv.transpose()*(5*m**4)
        Bf2=B2-V*m**5-vv*vv.transpose()*(5*m**4)
        Cf=C-V*x**5-vv*uv.transpose()*(5*x**4)
        F=join(Bf1,Cf,Cf.transpose(),Bf2)
        one_loss=(dot(t1,Bf1.solve(t1))-dot(t1,B1.solve(t1)))/2
        excess=(dot(t1,Bf1.solve(t1))+dot(t2,Bf2.solve(t2))-dot(T,F.solve(T)))/2
        return one_loss, excess-(-q**10).log1p()/2-angular_cost
    Tinv=full.solve(T)
    raw=(dot(t1,B1.solve(t1))+dot(t2,B2.solve(t2))-dot(T,Tinv))/2-(-q**10).log1p()/2
    def cross(z,u):
        return z*(arb(6).sqrt()*dot(z,u)**5)
    def gate(sample_root,L,t):
        y=cross(sample_root[0],sample_root[1])
        return dot(y,L.solve(t))**2/(2*(1-dot(y,L.solve(y))))
    cost=gate((z,u),B1,t1)
    X=arb_mat([cross(x,u).entries()+cross(x,v).entries() for x in [z,w]])
    kernel=arb_mat([[1,r**6],[r**6,1]])-X*full.solve(X.transpose())
    assert kernel[0,0]>0 and kernel.det()>0
    mu=X*Tinv
    cost2=dot(mu,kernel.solve(mu))/2
    return raw,cost,cost2,raw+2*cost-cost2-angular_cost
def mark(E,interval):
    lo=Z(interval); hi=lo+Z('1e-13')
    assert score(E,lo)>0 and score(E,hi)<0
    for _ in range(105):
        mid=(lo+hi)/2
        if score(E,mid)>0: lo=mid
        else:
            assert score(E,mid)<0
            hi=mid
    return lo.union(hi)
if __name__=='__main__':
    for E,eps,l,q,anchor,margin in rows:
        E=Z(E); q=Z(q); a=mark(E,anchor)
        raw,cost,cost2,gated=calculation(E,q,a)
        assert raw>0 and cost2>2*cost
        print(E.str(5),'q',q.str(4),'unmarked',raw.str(15),'one cost',cost.str(15),
              'two cost',cost2.str(15),'normalized marked pair',gated.str(15))
        assert gated<0
        specs={'.080':('.0014','4.60e-10'),'.130':('.0061','3.90e-8'),'.160':('.0121','3.21e-7')}
        cap,required=next((Z(v[0]),Z(v[1])) for k,v in specs.items() if q.contains(Z(k)))
        _,_,_,mixed=calculation(E,q,a,cap,Z('.73'))
        assert mixed>required
        frozen_one,frozen_pair=calculation(E,q,a,cap,Z('.73'),True)
        assert abs(frozen_one-cost)<Z('1e-25') and frozen_pair>required
        _,frozen_nomix=calculation(E,q,a,full_freeze=True)
        assert frozen_nomix<0
        print('full freeze unperturbed negative control',frozen_nomix.str(16))
        print('full frozen band (limiting)',frozen_one.str(16),frozen_pair.str(16))
        print('mixed projected same q',mixed.str(16),'cap t',cap.str(5),'cos .73, pure-atom mutation',gated.str(15))
        if E.contains(Z('1.60')):
            assert Z('-8.444e-12')<gated and gated<Z('-8.443e-12')
            # Removing the gate is an actual mutation: the same pair now has positive excess.
            assert raw>Z('9.68e-9')
