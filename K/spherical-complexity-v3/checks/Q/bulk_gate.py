"""Minimum two-bin gradient squared-norm discrepancy at the E=1.60 optimizer."""
from flint import arb as A, acb
from upper_cert import ab,b,g,saddle,alpha_q

def integrate(fun,lo,hi):
    res=acb.integral(fun,lo,hi,abs_tol=ab('1e-37'),rel_tol=ab('1e-37'))
    assert res.imag.contains(0) and res.real.rad()<ab('1e-32')
    return res.real

def real_roots(a,b1,c):
    assert abs(a)>0
    disc=b1*b1-4*a*c
    if disc<0: return []
    assert disc>0
    root=disc.sqrt()
    return [(-b1-root)/(2*a),(-b1+root)/(2*a)]

def verify():
    a=saddle(ab('1.60'));alpha,q0=alpha_q(a);beta=ab(7)/9
    dk=2-a;k=beta*dk;z=k+1/k
    # After x^2 cancels, the discrepancy divided by alpha^5 is
    # W*C^2-4g X*C +4g^2[(2+z)X-2zW].
    pol=[]
    for lo,hi in [('-1.8','-1.5'),('-.3','0')]:
        def weight(x,ana):return (4-x*x).sqrt(analytic=ana)/(2*A.pi()*beta*(2-x)*(z-x))
        W=integrate(weight,ab(lo),ab(hi))
        X=integrate(lambda x,ana:x*weight(x,ana),ab(lo),ab(hi))
        pol.append((W,-4*g*X,4*g*g*((2+z)*X-2*z*W)))
    def maximum(C):
        vals=[abs((a*C+b1)*C+c) for a,b1,c in pol]
        return alpha**5*vals[0].max(vals[1])
    candidates=[]
    for coeffs in pol:
        a,b1,c=coeffs
        candidates += [-b1/(2*a),*real_roots(a,b1,c)]
    for sign in (-1,1):
        candidates+=real_roots(*(x+sign*y for x,y in zip(*pol)))
    assert len(candidates)==10
    vals=[maximum(C) for C in candidates]
    least=vals[0]
    for val in vals[1:]:least=least.min(val)
    pos=min(range(len(vals)),key=lambda j:float(vals[j]))
    print('global minimum',least.str(22),'at C',candidates[pos].str(22),'candidate count',len(candidates))
    return maximum,least,candidates[pos]
if __name__=='__main__':
    m,least,witness=verify()
    assert least>ab('6.9336955740210319e-9') and least<ab('6.9336955740210320e-9')
    test=m(ab('2.83225'))
    assert test<ab('7e-9') and test>=least.lower()
    print('Stronger uniform 7e-9 fails at C=2.83225:',test.str(22))
