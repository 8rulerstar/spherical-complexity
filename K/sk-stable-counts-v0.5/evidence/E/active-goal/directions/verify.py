"""Directed enclosures for the spectral atom and its field-coordinate cosine test."""
import csv
from pathlib import Path
from flint import arb as A, acb as C, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 140

def cdf(x):
    return (-x / A(2).sqrt()).erfc() / 2

def free(t):
    mills = (-t*t/2).exp() / ((2*A.pi()).sqrt()*cdf(t))
    return t + mills, 1 - mills*(t + mills)

def increasing_root(fn,lo,hi):
    lo,hi=A(lo),A(hi)
    assert fn(lo)<0<fn(hi)
    for _ in range(100):
        mid=(lo+hi)/2
        res=fn(mid)
        if res<0:lo=mid
        elif res>0:hi=mid
        else:break
    return lo.union(hi)

def parameters(e):
    m,d=2*e,2-2*e
    def shape(u):
        precision=1+u*u/((1+u)*d)
        t=increasing_root(lambda t:free(t)[0]-m*precision.sqrt(),0,3)
        return precision,t,free(t)[1]/precision
    def root_eq(u):
        return d*(1+u)-shape(u)[2]
    u=increasing_root(root_eq,'0','0.6')
    a,t,v=shape(u)
    p=u/(u+d)
    residual=d/((1+u)*(d+u))
    return m,d,u,a,t,v,p,residual

def coordinate_test(params,frequency):
    m,d,u,a,t,v,p,residual=params
    k=A(frequency)
    b=k*p.sqrt()*d/(v*a.sqrt())
    phase=k*p.sqrt()*(1-d*m/v)+b*t
    damp=(-(k*k*residual+b*b)/2).exp()
    expectation=damp*(C(0,phase).exp()*cdf(C(t,b))/cdf(t)).real
    return expectation-(-k*k/2).exp()

def main():
    rows=[]
    for energy in ('.673','.68','.69','.70','.72','.74','.75','.76'):
        params=parameters(A(energy))
        m,d,u,a,t,v,p,residual=params
        assert 0<u<1 and 0<p<1 and 0<residual<1 and v<m*d and m*m>v
        assert -1<m-v/d<1
        val=coordinate_test(params,2)
        assert val<0
        rows.append((energy,str(v),str(p),str(residual),str(val)))
        print(energy,'v*',v,'edge mass',p,'cosine difference',val)
        if energy=='.75':
            assert val<A('-.03365015') and val>A('-.03365017')
            assert p>A('.39094') and p<A('.39095')
            assert val>A('-.034')
            print('strengthened cosine deficit >= .034 fails at .75')
    with (HERE/'coordinates.csv').open('w',newline='') as out:
        w=csv.writer(out);w.writerow(('energy','optimal_variance','mass_at_two','residual_variance','cosine_minus_normal'));w.writerows(rows)
if __name__ == '__main__':main()
