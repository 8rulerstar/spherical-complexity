"""Compare the cubic truncation at fixed depths to the common-band upper."""
import csv
from pathlib import Path
import sys
from flint import arb as A, ctx
import mpmath as mp

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root/'numbers'))
from independent import integral_rate
ctx.prec = 192
mp.mp.dps = 55

def inputs(name):
    with (root/name).open() as file:
        return list(csv.DictReader(file))

# Endpoints rounded out from E/active-goal/spectral/verify.log.
ec = A('.67213297588087786486107977838').union(A('.67213297588087786486107980619'))
coefficient = A('14.40609703287438975601863246').union(A('14.40609703287438975601863823'))

def integrals(t,j):
    return mp.quad(lambda h: h**j*mp.exp(t*h-h*h/2), [0,2,5,mp.inf])

def mean(t):
    return t+mp.npdf(t)/mp.ncdf(t)

def critical(t):
    m=mean(t)
    return 1-m*(m-t)+m-2

t0=mp.findroot(critical,(1,1.2)); e0=mean(t0)/2
moments=[integrals(t0,j) for j in range(4)]
mu,second,third=(x/moments[0] for x in moments[1:])
v=second-mu**2
central3=third-3*mu*second+2*mu**3
slope=2+2*central3/v
c=slope**3/(6*v**3)
assert ec.contains(A(mp.nstr(e0,48))) and coefficient.contains(A(mp.nstr(c,48)))
rows=inputs('numbers/bounds.csv'); ts=inputs('strict/parameters.csv')
assert len(rows)==len(ts)==5
for row,test in zip(rows,ts):
    assert row['e']==test['energy']
    depth=A(row['e']); sigma=A(row['Sigma_lo']).union(A(row['Sigma_hi']))
    u=A(row['U_lo']).union(A(row['U_hi'])); g=A(test['decrement'])
    proxy=sigma-coefficient*(depth-ec)**3
    diff=proxy-(u-g)
    e=mp.mpf(row['e']); x=mp.findroot(lambda t:mean(t)-2*e,1)
    expected=integral_rate(x,mp.mpf(1),e)[0]-c*(e-e0)**3
    assert proxy.contains(A(mp.nstr(expected,48)))
    print(row['e'],'cubic truncation',proxy.str(24),'minus improved global upper',diff.str(17))
    if row['e']=='.72':
        assert diff>A('3.04e-6') and diff<A('3.06e-6')
        print('using the cubic truncation as a local lower violates the certified global upper here')
    else:
        assert diff<0
