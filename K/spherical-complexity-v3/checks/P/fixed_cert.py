"""Certified directional trial rates and closed (small, remote) overlap covers."""
from fractions import Fraction as F
from flint import arb as I, ctx

ctx.prec=180
C, B = I(7)/10, I(3)/10
A, X2, G = 2*C+6*B, 2*C+30*B, (C/2).sqrt()
PARAMETERS=[
    ('1.60','.40919','.99514','.10956','.40300'),
    ('1.63','.40622','.99075','.12978','.40907'),
    ('1.66','.41466','.99278','.10927','.39612'),
]
def rat(x):
    return I(x.numerator)/x.denominator

def constants(E,k,j,z):
    w=[1-z,z]; ks=[k,j]; ds=[1-k,1-j]
    d=sum(a*v for a,v in zip(w,ds))
    mark=2-d; var=d+z*(1-z)*(k-j)**2
    n0=w[0]*ds[0]*(1+j*j)+w[1]*ds[1]*(1+k*k)
    n1=w[0]*ds[0]*j+w[1]*ds[1]*k
    fac=(n0+(n0*n0-4*n1*n1).sqrt())/2
    ell=fac.log()+(n1/fac)**2/2-(1+k*k+j*j)/2
    r=(6*E-4*G*mark)/X2.sqrt()
    if r>2:
        v=2/(r+(r*r-4).sqrt()); om=v*v/2-v.log()
    else:
        assert r>-2 and r<2
        om=r*r/4-I(1)/2
    J=(1+(X2/(6*B)).log())/2+om-(E-G*mark)**2/(2*B)-C*var/(6*B)+ell/2
    raw=(1+(X2/A).log())/2+om-mark**2/4-(E-G*mark)**2/(2*B)
    Q=(2/I.pi()+(2/I.pi()).sqrt())*sum(a/v for a,v in zip(w,ds))
    m1=I(0);m2=I(0)
    for i in range(2):
        for l in range(2):
            u,v=ds[i],ds[l]; t=1-ks[i]*ks[l]; W=w[i]*w[l]*u*v
            m1+=W/t
            m2+=W/(ks[i]*ks[l])*(1-u*u-v*v+u*u*v*v/t)
    m1=m1.sqrt();m2=m2.sqrt()
    R=abs(E+G*mark-4*G)
    return mark,var,J,raw,Q,R*R/B,4*G*R/B*m1+4*G*G/(6*B)*m2,4*G*G*5/(6*B)*m1*m1

def remote(x,E,a,twoloss):
    y=G*a; z=E-y
    h=2*C+6*B*x*x; den=6*B*(1+x)*(A+h)/A**2
    st=h+6*B*(1+x)+2*C+30*B*x*x
    k1=2*C;k2=6*B*x*x;d1=C*(1+x);d2=B*(1+x**3)
    st-=x*(k1*k1/d1+k2*k2/d2)
    if not st>0: return None
    return -(x*den).log1p()/2+x*(y*y/d1+x*x*z*z/d2-(y*k1/d1+z*k2/d2)**2/st)+twoloss

def bound_local(q, Q, k0,k1,k2, planes, near=False):
    if near:
        # Monotone q^{-3} times the log term via -log(1-t) <= t/(1-t).
        return Q**3*(q**7/(2*(1-q**10))+k0*q**3)+k1*Q**(I(3)/2)*q**(I(7)/2)+k2*q**4
    lo=q.lower();hi=q.upper()
    H=(lo/Q)**(I(3)/2)
    for b,s in planes:
        low=(lo-b)*s
        if low>H: H=low
    return (-(1-hi**10).log()/2+k0*hi**6)/(H*H)+k1*hi**5/H+k2*hi**4

def cover(lo,hi,test,bound):
    stack=[(lo,hi)]; accepted=[]
    while stack:
        left,right=stack.pop()
        v=test(rat(left).union(rat(right)))
        if v is not None and v<bound:
            accepted.append((left,right,v.upper()));continue
        mid=(left+right)/2
        exact=test(rat(mid))
        if exact is not None and exact>bound:
            return False,mid,exact
        assert right-left>F(1,2**53),(left,right,v)
        stack.extend(((left,mid),(mid,right)))
    accepted.sort()
    assert accepted[0][0]==lo and accepted[-1][1]==hi
    assert all(p[1]==n[0] for p,n in zip(accepted,accepted[1:]))
    return True,len(accepted),max(i[2] for i in accepted)

def one(pars):
    E,k,j,z,q=(I(t) for t in pars); qr=F(pars[-1])
    a,v,J,raw,Q,k0,k1,k2=constants(E,k,j,z)
    # Four cuts per binary octave, including both tails.
    planes=[]
    for idx in range(-6,241):
        T=I(2)**(-I(idx)/4)
        if T>4: continue
        bnd=I(0); residual=I(0)
        for w,u in [(1-z,k),(z,j)]:
            d=1-u
            bnd+=w*((u*T).sqrt()/d).atan()/u.sqrt()
            residual+=w*d/(d*d+u*T)
        bnd*=2/I.pi()
        slope=T.sqrt().sqrt()/((2/I.pi()).sqrt()*residual)
        planes.append((bnd,slope))
    local=lambda t:bound_local(t,Q,k0,k1,k2,planes)
    cut=F(1,256)
    assert bound_local(rat(cut),Q,k0,k1,k2,planes,True)<I('.48')
    mid=cover(cut,qr,local,I('.498'))
    far=lambda x:remote(x,E,a,2*(raw-J))
    rem=cover(qr*qr,F(1),far,-I('.000001'))
    # Same box tests with stronger demands, exhibiting computed violations.
    badloc=cover(qr-F(1,100000),qr,local,I('.1'))
    badrem=cover(qr*qr,qr*qr+F(1,100000),far,-I('.002'))
    assert mid[0] and rem[0] and not badloc[0] and not badrem[0],(mid,rem,badloc,badrem)
    assert J>I('.017') and raw>J
    print(f'E={pars[0]} k,j,z={pars[1:4]} r={pars[4]}')
    print('a',a.str(24),'v',v.str(24),'J',J.str(30),'raw-minus-J',(raw-J).str(17))
    print('Local cells, max upper',mid[1],mid[2].str(12),'remote cells, max upper',rem[1],rem[2].str(12))
    print('Failed strengthened local proxy at q',badloc[1],badloc[2].str(12),'remote at x=q^2',badrem[1],badrem[2].str(12))
    return J
if __name__=='__main__':
    out=[one(pars) for pars in PARAMETERS]
    assert all(j>I(t) for j,t in zip(out,['.0608342','.0404512','.0182256']))
