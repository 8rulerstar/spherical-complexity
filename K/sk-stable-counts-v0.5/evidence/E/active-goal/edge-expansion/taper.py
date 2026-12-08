"""Check the unequal terminal and single-cell profiles with direct pivots and quadrature."""
from math import ceil, log1p
from scipy.integrate import quad

def shape(x,M):
    h=M/2
    if x<=h:
        return 1/(1+x),-1/(1+x)**2
    return (M-x)/h/(1+h),-1/h/(1+h)

def cost(s,M):
    cells=ceil(M/s)
    rs=[s*shape(i*M/cells,M)[0] for i in range(cells+1)]
    trial=[]
    rho=0
    for r,t in reversed(list(zip(rs,rs[1:]))):
        a=-(r-t+r*t)/(2+t)
        b=1+a
        rho=(rho-a*(1+rho)-(b-1))/(1+rho)
        assert abs(rho-r)<2e-12
        trial.append(a*a/4+(a-log1p(a))/2)
    return sum(trial)/s**3

for span in (4,12,30):
    expected=quad(lambda x:(shape(x,span)[0]**2-shape(x,span)[1])**2/8,
                  0,span,points=[span/2],epsabs=1e-13)[0]
    residual=1/6+quad(lambda x:(shape(x,span)[0]**2+shape(x,span)[1])**2/8,
                    0,span,points=[span/2],epsabs=1e-13)[0]
    assert abs(residual-expected)<2e-13
    assert 1/6<expected<1/6+4/span**3
    steps=[cost(s,span) for s in (.002,.0005,.000125)]
    assert abs(steps[-1]-expected)<abs(steps[0]-expected)/8
    assert abs(steps[-1]-expected)<3e-5
    assert not abs(steps[-1]-expected/2)<3e-5
    print('scaled length',span,'action quadrature',expected,'discrete refinements',steps)
