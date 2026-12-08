"""Verify both the general signed-edge identity and an unequal exact discrete example."""
from itertools import product
from math import comb, prod
from flint import fmpq, fmpq_mpoly_ctx

ring=fmpq_mpoly_ctx.get(("u1","u2","h1","h2","j1","j2"))
u1,u2,h1,h2,j1,j2=ring.gens()
mq1=(1,1,u1,h1,j1)
mq2=(1,1,u2,h2,j2)

def signed_moment(k):
    return sum((-1)**(k-i)*comb(k,i)*mq1[i]*mq2[i] for i in range(k+1))

unsigned=(u2**2*(j1-u1**2)+u1**2*(j2-u2**2))/8
fourth=unsigned-signed_moment(3)/6-(signed_moment(4)-3*signed_moment(2)**2)/24
kappa=(j1-3*u1**2)*(j2-3*u2**2)
assert 24*fourth+kappa+2-6*u1**2*u2**2==0
normal=fourth.compose(u1,u2,h1,h2,3*u1**2-2,3*u2**2-2)
pair=fmpq(1,6)+normal-fourth
assert pair-kappa/24==0
print('two unequal row identity:',pair)

def direct(law1,law2):
    a,b=(sum(p*t*t for t,p in rows) for rows in (law1,law2))
    e2=e3=e4=projection=fmpq(0)
    for (x,px),(y,py) in product(law1,law2):
        wt=px*py
        z=x*y-1
        e2+=wt*z*z
        e3+=wt*z**3
        e4+=wt*z**4
        projection+=wt*(b*b*(x*x-a)**2+a*a*(y*y-b)**2)/8
    i4=projection-e3/6-(e4-3*e2**2)/24
    i4g=(6*a*a*b*b-6)/24
    cumulants=[sum(p*t**4 for t,p in law)-3*v*v for law,v in ((law1,a),(law2,b))]
    return fmpq(1,6)+i4g-i4,prod(cumulants)

if __name__=='__main__':
    R=fmpq
    # Positive, mean-one T's, not required to share either higher moment.
    v,k=direct([(R(0),R(1,3)),(R(3,2),R(2,3))],
               [(R(1,4),R(2,3)),(R(5,2),R(1,3))])
    assert k!=0 and v==k/24 and v!=k/23
    print('independent four-point expectation:',v,'shifted 1/23 proposal:',k/23)
