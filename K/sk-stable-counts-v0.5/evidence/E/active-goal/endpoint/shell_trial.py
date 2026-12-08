"""Directed enclosures for a fixed three-step finite-temperature SK trial."""
import csv
from functools import lru_cache
from pathlib import Path
from flint import arb as A, ctx

ctx.prec = 160
ROOT = Path(__file__).resolve().parent
SCALE = 10**35
RR = (A(2) * A.pi()).sqrt()
SQRT2 = A(2).sqrt()
A0, B0, C0 = map(A, (".367", "1.17", "3.549"))
S, T = map(A, (".558", ".909"))
WIDTH = A(1) - T
DEN = 256
STEP = A(1) / DEN
OUT, MID = 6 * DEN, 5 * DEN
BETAS = (4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20, 24, 28, 32, 40)
DEPTHS = (".750", ".755", ".758", ".760", ".761", ".762", ".7625", ".763", ".7631", ".76317", ".7632")


def Phi(x):
    return (-x / SQRT2).erfc() / 2


def density(x):
    return (-x*x/2).exp() / RR


def down(x):
    return int((x * SCALE).lower().floor().unique_fmpz())


def up(x):
    return int((x * SCALE).upper().ceil().unique_fmpz())


def moment(x, k):
    """E exp(k |N(x, WIDTH)|), including negative k."""
    s = WIDTH.sqrt()
    return (k*k*WIDTH/2).exp() * ((k*x).exp()*Phi(x/s+k*s) + (-k*x).exp()*Phi(-x/s+k*s))


@lru_cache(None)
def weights(layer):
    variance, count = (S, OUT) if layer == 'outer' else (T-S, MID)
    sd = variance.sqrt()
    rows = []
    for j in range(count):
        u, v = j * STEP / sd, (j+1) * STEP / sd
        mass = Phi(-u) - Phi(-v)
        toward = (sd*(density(u)-density(v))-j*STEP*mass)/STEP
        assert mass-toward>0 and toward>0
        rows.append((down(mass+toward), up(toward), up(mass-toward)))
    return rows


def integrate(i, weights, lower, upper):
    lo = hi = 0
    for j,(ll,rr,uu) in enumerate(weights):
        p, m = i+j, i-j
        lo += ll*(lower[p]+lower[abs(m)])-rr*(upper[abs(p-1)]+upper[abs(m+1)])
        hi += uu*(upper[p]+upper[abs(m)])+rr*(upper[p+1]+upper[abs(m-1)])
    return A(max(0,lo))/SCALE**2, A(hi)/SCALE**2


def compute(temp, order=6):
    beta = A(temp)
    assert beta>C0 and order>=2 and order%2==0
    power = C0 / beta
    lo = []
    hi = []
    for i in range(OUT+MID+1):
        x = i*STEP
        acc = moment(x,C0)
        coef = A(1)
        for j in range(1,order+1):
            coef *= (power-j+1)/j
            term = coef*moment(x,C0-2*beta*j)
            acc += term
        lw,uw = acc, acc-term
        assert lw>0 and term<0
        lo.append(down(lw**(B0/C0)))
        hi.append(up(uw**(B0/C0)))
    mid_w = weights('middle')
    out_w = weights('outer')
    mid_var = T-S
    factor = 2**(B0/beta) * 2 * A(2)**(B0/C0) * (B0*C0*WIDTH/2+B0**2*mid_var/2).exp()
    tail = factor * Phi((B0*mid_var-MID*STEP)/mid_var.sqrt())
    lo2, hi2 = [], []
    for i in range(OUT+1):
        lb, ub = integrate(i,mid_w,lo,hi)
        lo2.append(down(lb**(A0/B0)))
        hi2.append(up((ub+tail*(B0*i*STEP).exp())**(A0/B0)))
    lb, ub = integrate(0,out_w,lo2,hi2)
    ub += 2*factor**(A0/B0)*(A0*A0*S/2).exp()*Phi((A0*S-OUT*STEP)/S.sqrt())
    cost = (A0*S**2+B0*(T*T-S*S)+C0*(1-T*T))/4
    return beta*(lb.log()/A0-cost), beta*(ub.log()/A0-cost)


def main():
    from math import nextafter, inf
    disp_lo = lambda x: nextafter(float(x.lower()), -inf)
    disp_hi = lambda x: nextafter(float(x.upper()), inf)
    vals = {b: compute(b) for b in BETAS}
    with (ROOT/'pressure.csv').open('w') as f:
        w=csv.writer(f); w.writerow(('beta','trial_pressure_lo','trial_pressure_hi'))
        for b,(lo,hi) in vals.items(): w.writerow((b,disp_lo(lo),disp_hi(hi)))
    with (ROOT/'bounds.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('energy','beta','trial_minus_beta_e_lo','trial_minus_beta_e_hi'))
        for estr in DEPTHS:
            e = A(estr)
            b = min(vals,key=lambda k:float((vals[k][1]-k*e).upper()))
            lo,hi=(v-b*e for v in vals[b]);assert lo>0 and hi>lo
            w.writerow((estr,b,disp_lo(lo),disp_hi(hi)))
            print(estr,b,lo,hi,flush=True)
            if estr=='.763':
                assert hi<A('.03') and lo>A('.0001')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    main()
