"""Closed parametric evaluation of KDK Eqs. (39),(40),(49),(58) on
the supersymmetric dominant-minimum branch, specialized to 2+6."""
from mpmath import mp


def profile(q):
    a,b=mp.mpf('.7'),mp.mpf('.3')
    A,B=2*a+6*b,2*a+30*b
    f=a*q*q+b*q**6
    fp=2*a*q+6*b*q**5
    d=2*a+30*b*q**4
    L=1-q
    h=1/mp.sqrt(d)
    r=L/((A-fp)*h)
    beta=(h-r)/L
    t=1-f-L*fp
    moment=t-(mp.log(h/r)+r/h-1)/(beta*beta)
    # Integral of sqrt(2a+30b*x^4) on [0,q].
    low=mp.sqrt(2*a)*q*mp.hyp2f1(-mp.mpf('.5'),mp.mpf('.25'),
                                  mp.mpf('1.25'),-15*b*q**4/a)
    energy0=low+(r*(A-fp)+beta*t+mp.log(h/r)/beta)/2
    energy=energy0+beta*moment/2
    val=-beta**2*moment/2
    mu=1/r+B*r
    return energy,val,mu,r,beta


def landmarks():
    B=mp.mpf('10.4')
    qa=mp.findroot(lambda q:profile(q)[3]-1/mp.sqrt(B),(.275,.280))
    qb=mp.findroot(lambda q:profile(q)[1],(.378,.382))
    return qa,qb


def solve(E,guess):
    q=mp.findroot(lambda q:profile(q)[0]-E, guess)
    return (q,*profile(q))


if __name__=='__main__':
    mp.dps=55
    qm,qg=landmarks()
    print('edge at Q, E:',mp.nstr(qm,28),mp.nstr(profile(qm)[0],28))
    print('ground at Q, E:',mp.nstr(qg,28),mp.nstr(profile(qg)[0],28))
    assert abs(profile(qg)[0]-mp.mpf('1.68715113483402292488896463202014'))<mp.mpf('1e-30')
    for s in ('1.68','1.683','1.686','1.6869'):
        q,_,v,mu,_,_=solve(mp.mpf(s),(.29,.39))
        print(s,mp.nstr(q,27),mp.nstr(v,29),mp.nstr(mu,23))

