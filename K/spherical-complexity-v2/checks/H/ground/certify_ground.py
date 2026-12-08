"""Directed Chen-Sen energy, AZ phase criterion, and semicircle index parameters."""
from flint import arb as R, acb as C, ctx
ctx.prec=192
def cfunc(z):
    return ((1+z)*z.log1p()-z)/(z*z)
def sign(x):
    if x>0: return 1
    if x<0: return -1
    raise ArithmeticError(x)
def bracket(fun,left,right):
    left,right=R(left),R(right); s=sign(fun(left))
    assert s==-sign(fun(right))
    for _ in range(145):
        mid=(left+right)/2
        if sign(fun(mid))==s:
            left=mid
        else:
            right=mid
    return left.union(right)
def pretty(x):
    return x.str(32)
def run(p,cstr,qbox):
    c=R(cstr)
    f=lambda s:c*s*s+(1-c)*s**p
    u=lambda s:2*c*s+(1-c)*p*s**(p-1)
    v=lambda s:2*c+(1-c)*p*(p-1)*s**(p-2)
    b=u(1)
    z=bracket(lambda x:cfunc(x)-1/b,'0.1','10')
    trial=(b+z)/(b*(1+z)).sqrt()
    alg=C.integral(lambda s,an:v(s).sqrt(analytic=an),0,1).real
    phase_expr=2*c*z-p*(1-c)
    print('p',p,'c',cstr,'z',pretty(z),'phase expression',pretty(phase_expr))
    if p==3 or phase_expr<0:
        assert p==3 or phase_expr<0
        print('phase 1RSB','P',pretty(trial),'A_alg',pretty(alg))
        return
    cf=R(p*p*(p-1))/((p-2)*(p*p+p+6))
    assert phase_expr>0 and c<cf
    def profile(q):
        h=v(q).rsqrt()
        d=(1-q)/((b-u(q))*h)
        a=(h-d)/(1-q)
        return h,d,a
    def contact(q):
        h,d,a=profile(q)
        return 1-f(q)-(1-q)*u(q)-((h/d).log()+d/h-1)/a**2
    q=bracket(contact,*qbox)
    h,d,a=profile(q)
    low_piece=q*C.integral(lambda s,an:v(q*s).sqrt(analytic=an),0,1).real
    ground=low_piece+(b*d-u(q)*h+a*(1-f(q))+(h/d).log()/a)/2
    assert alg<ground<trial
    print('phase 1-FRSB','q',pretty(q),'Delta',pretty(d),'a',pretty(a))
    print('P',pretty(ground),'A_alg',pretty(alg),'restricted 1RSB',pretty(trial))
    if (p,cstr)==(6,'.7'):
        assert R('1.68715113483402292488896463202013')<ground<R('1.68715113483402292488896463202015')
        assert R('1.68689144805850782752488100854436')<alg<R('1.68689144805850782752488100854439')
        for name,target in [('ground vs supplied trial','1.68717'),('algorithmic reach','1.66'),('shifted reach','1.69')]:
            val=ground if name.startswith('ground') else alg
            passed=val>R(target)
            assert passed or val<R(target)
            print(name,'>',target,passed)
            assert passed==(name=='algorithmic reach')
        for es in ('1.60','1.63','1.66'):
            rho=R(es)/alg
            alpha=R(1)/2+(rho.asin()+rho*(1-rho*rho).sqrt())/R.pi()
            print('critical depth',es,'index fraction',pretty(alpha),'coindex fraction',pretty(1-alpha))
            assert 0<alpha<1 and R(es)<alg
if __name__=='__main__':
    for args in [(6,'.7',('.37','.39')),(6,'.5',('.15','.19')),(4,'.7',('.12','.16')),(3,'.7',None)]:
        run(*args)
