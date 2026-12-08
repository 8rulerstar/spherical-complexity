"""Independent angular-coordinate quadrature of the finite taper and its rate loss."""
from pathlib import Path
import csv
import mpmath as mp

mp.mp.dps = 75
root = Path(__file__).resolve().parent
pi = mp.pi
epsilon = mp.mpf('1e-22')
cut = 2 * mp.asin(mp.sqrt(epsilon) / 2)

def solve(depth):
    mean = 2 * mp.mpf(depth)
    d = 2 - mean
    Phi = mp.ncdf
    phi = mp.npdf
    def equations(t, u):
        a = 1 + u**2 / (d*(1+u))
        mills = phi(t)/Phi(t)
        return (t+mills)/mp.sqrt(a)-mean, (1-mills*(t+mills))/a-d*(1+u)
    t,u = mp.findroot(equations, (mp.mpf('1.2'), mp.mpf('.10')))
    a = 1 + u**2/(d*(1+u))
    v = d*(1+u)
    r = mean-v/d
    atom = 1-d/(1-r)
    def y(theta):
        return 4*mp.sin(theta/2)**2
    def poly(theta):
        dist = y(theta)
        return dist*((1-r)**2+r*dist)/d
    def bulk(theta):
        return 2*mp.sin(theta)**2/pi
    def weighted(theta):
        return 2*d*mp.cos(theta/2)**2 / (pi*((1-r)**2+r*y(theta)))
    def band(fn):
        return cut*mp.quad(lambda s:fn(cut*s), [0,mp.mpf('.5'),1])
    flat = 1/poly(cut)
    target = atom+band(weighted)
    height = (target-flat*band(bulk))/band(lambda th:(1-y(th)/epsilon)*bulk(th))
    assert height>0
    def ramp(th):
        return flat+height*(1-y(th)/epsilon)
    def moment_gap(j):
        return atom*2**j+band(lambda th:(2*mp.cos(th))**j*(weighted(th)-ramp(th)*bulk(th)))
    c0, c1, c2 = map(moment_gap,range(3))
    assert abs(c0)<mp.mpf('1e-60') and abs(c1)<epsilon and abs(c2)<4*epsilon
    def correction(th):
        x = 2*mp.cos(th)
        return c1*x+c2*(x*x-1)
    pband = band(lambda th:(ramp(th)+correction(th))*bulk(th))
    band_shift = band(lambda th: (2*mp.cos(th)-mean)*(ramp(th)+correction(th))*bulk(th))/pband
    def kl_inner(th):
        if th==0:
            return mp.mpf(0)
        w = poly(th)*(ramp(th)+correction(th))
        return (w-1-mp.log(w))*bulk(th)
    def kl_outer(th):
        z = poly(th)*correction(th)
        return (z-mp.log1p(z))*bulk(th)
    loss = (band(kl_inner)+mp.quad(kl_outer,[cut,mp.mpf('0.5'),1,mp.pi]))/2
    def discrepancy(p,h):
        rootp = mp.sqrt(p)
        residual = 1-p*(1+h*h/v)
        def integral(z):
            H = (t+z)/mp.sqrt(a)
            return phi(z)*mp.cos(2*rootp*(1+h*(H-mean)/v))
        return mp.exp(-2)-mp.exp(-2*residual)*mp.quad(integral,[-t,1,4,mp.inf])/Phi(t)
    D = discrepancy(atom,d)
    Dband = discrepancy(pband,band_shift)
    assert D>0 and Dband>3*D/4 and loss>0
    kappa = (3*D/8)**2/2-2*epsilon**mp.mpf('1.5')/(3*pi)*mp.log(1+32/D)
    return pband,loss,kappa

with (root/'smooth-costs.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows)==5
for row in rows:
    pb, loss, kappa = solve(row['e'])
    number = lambda key: mp.mpf(row[key].split()[0].strip('['))
    assert abs(pb-number('smoothed_band_mass')) < mp.mpf('1e-15')
    assert 0 < loss < number('single_loss_upper_estimator')
    assert mp.almosteq(kappa,number('pair_excess_lower_estimator'),rel_eps=mp.mpf('1e-16'))
    print(row['e'],'actual annealed loss',mp.nstr(loss,24),'band ratio excess floor',mp.nstr(kappa,23),flush=True)
