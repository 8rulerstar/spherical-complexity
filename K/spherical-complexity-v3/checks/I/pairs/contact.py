"""Certify quartic contact at the Schur threshold and optimize radial witnesses."""
from fractions import Fraction as F
from flint import arb_series as Series
from certify import R,C,B,A,XI2,G,S,rational,logquot,excess_over_square,certify,one

def normalised_derivative(x,E,a):
    # Forward-mode interval differentiation of R(x)=Delta(sqrt(x))/x.
    X=Series([x,1],prec=2)
    y,z=G*a,E-G*a
    h=2*C+6*B*X*X
    L=6*B*(1+X)*(A+h)/(A*A)
    P=h+6*B*(1+X)+2*C+30*B*X*X
    d1=C*(1+X);d2=B*(1+X**3)
    k1=2*C;k2=6*B*X*X
    T=P-X*(k1*k1/d1+k2*k2/d2)
    w=X*L
    assert T[0]>0 and 1+w[0]>0
    lom=R(1).min(1+w[0].lower());him=R(1).max(1+w[0].upper())
    qp=(-1/(2*lom**2)).union(-1/(2*him**2))
    if w[0]>R("0.01"):
        qp=(1/(1+w[0])-logquot(w[0]))/w[0]
    lq=Series([logquot(w[0]),qp*w[1]],prec=2)
    y0=-L*lq/2+y*y/d1+z*z*X*X/d2-(y*k1/d1+z*k2/d2)**2/T
    return y0[1]

def quartic(E,a,bound):
    # Assumes exactly a=2-s. Hence R(0)=0 by the algebraic identity in PROOF.md.
    assert a==R(23)/16 and (2-S-a).contains(0)
    cut=F(1,1024)
    x=R(0).union(rational(cut))
    near=normalised_derivative(x,E,a)
    if near>bound: return False,F(0),near
    assert near<bound
    todo=[(cut,F(1))]
    leaves=[]
    while todo:
        lo,hi=todo.pop()
        x=rational(lo).union(rational(hi));mid=(lo+hi)/2
        try:
            v=excess_over_square(x,E,a)/x
        except ValueError:
            v=None
        if v is not None and v<bound:
            leaves.append((lo,hi,v.upper()));continue
        vm=excess_over_square(rational(mid),E,a)/rational(mid)
        if vm>bound: return False,mid,vm
        assert hi-lo>F(1,2**50)
        todo.extend(((lo,mid),(mid,hi)))
    leaves.sort()
    assert leaves[0][0]==cut and leaves[-1][1]==1
    assert all(u[1]==v[0] for u,v in zip(leaves,leaves[1:]))
    return True,len(leaves),max(near.upper(),max(x[2] for x in leaves))

def main():
    ac=R(23)/16
    assert ac==R(23)/16
    h=4*G;slope=(2*G*XI2-6*B*h)/(XI2-B*h*h)
    Et=ac/slope
    for e,v in [(Et,'-.05'),(R('1.66'),'-.008')]:
        res=quartic(e,ac,R(v));assert res[0]
        failed=quartic(e,ac,R('-.2'));assert not failed[0]
        print('E',e.str(20),'a=23/16, PASS Delta/q^4 <',v,'cells and worst bound',res[1],res[2].str(12))
        print('FAIL shifted quartic -0.2; derivative enclosure',failed[2].str(14))
    for e in ('1.60','1.63'):
        E=R(e);cap=(6*E-2*XI2.sqrt())/h
        ok,n,worst=certify(E,cap,R('-.01'))
        assert ok
        x=2;J=(1+(XI2/A).log())/2+R(1)/2-cap*cap/4-(E-G*cap)**2/(2*B)
        print(e,'limiting maximum exponent',J.str(24),'a at edge',cap.str(17),'< -0.01 q^2,',n,'leaves',worst.str(12))
        ok,where,mut=certify(E,cap,R('-.20'));assert not ok
        print('FAIL -0.20 at x',where,mut.str(14))
    gap,J=one(R('1.66'),ac)
    assert J>R('.01019') and gap>R('.10')
    print('1.66 a=23/16 robust Hessian margin',gap.str(22),'J',J.str(25))
if __name__=='__main__':main()
