"""Enclose the scalar spectral optimization and the attained variance-cap count."""
import csv
from decimal import Decimal
from pathlib import Path

from flint import arb, ctx

ctx.prec = 256
HERE = Path(__file__).absolute().parent
DEPTHS = (".675", ".68", ".69", ".70", ".72")
DECIMALS = 28


def moments(t):
    root_two = arb(2).sqrt()
    probability = (-t / root_two).erfc() / 2
    mills = (-t**2/2).exp() / ((2*arb.pi()).sqrt()*probability)
    mean = t + mills
    return probability, mean, 1-mills*mean, mills


def increasing_crossing(fn, left, right):
    left, right = arb(left), arb(right)
    assert fn(left) < 0 < fn(right)
    for _ in range(159):
        middle = (left+right)/2
        sign = fn(middle)
        if sign < 0:
            left = middle
        else:
            assert sign > 0
            right = middle
    return left.union(right)


def angle(u):
    return ((1+u).log()-u+u**2/2)/2


def point(depth):
    e = arb(depth)
    m, k = 2*e, 2-2*e

    def law(t):
        cdf, mean, var, mills = moments(t)
        a = (mean/m)**2
        v = var/a
        row = (2*cdf).log()-a.log()/2+(1-t*mills-v)/2-e**2
        return a, v, row

    # The roots are isolated by signs. At fixed m increasing t decreases v.
    t0 = increasing_crossing(lambda t: moments(t)[1]-m, 0, 3)
    t1 = increasing_crossing(lambda t: k-law(t)[1], t0.upper(), 3)
    def saddle(t):
        a, v, _ = law(t)
        u = v/k-1
        return a-1-u*u/(k*(1+u))

    tstar = increasing_crossing(saddle, t0.upper(), t1.lower())
    a, v, Jstar = law(tstar)
    Jcap = law(t1)[2]
    Sigma = law(t0)[2]
    u = v/k-1

    assert 0 < u < 1 and v < law(t0)[1]
    U = Jstar-angle(u)
    assert Sigma-angle(arb(1)) < U
    assert 0 < Jcap < U < Sigma
    # Check both primal and dual formulas algebraically using interval arithmetic.
    p = tstar*a.sqrt()
    g = (1-a)/2
    dual = ((2*moments(tstar)[0]).log()-a.log()/2+p*p/(2*a)+m*m/4
            -p*m-g*(m*m+k*(1+u))-angle(u))
    assert U.overlaps(dual) and U.rad() < arb('1e-41')
    return {"U":U, "Jcap":Jcap, "U_minus_Jcap":U-Jcap, "v_star":v,
            "u_star":u, "a_star":a, "p_star":p, "Sigma":Sigma}


def corners(ball):
    scale = 10**DECIMALS
    low = int((ball.lower()*scale).floor().fmpz())
    high = int((ball.upper()*scale).ceil().fmpz())
    assert high-low == 1
    return [f"{x//scale}.{x%scale:0{DECIMALS}d}" for x in (low,high)]


def below(ball, barrier):
    cut = arb(barrier)
    if ball < cut:
        return True
    assert ball > cut
    return False


def main():
    assert __debug__
    rows = []
    for depth in DEPTHS:
        values = point(depth)
        row = {"e": depth}
        for name, ball in values.items():
            row[name+"_lo"], row[name+"_hi"] = corners(ball)
        rows.append(row)
        print('e',depth,'U',row['U_lo'],row['U_hi'],'L',row['Jcap_lo'],
              row['Jcap_hi'],'difference',row['U_minus_Jcap_lo'],row['U_minus_Jcap_hi'])
        if depth == ".70":
            assert below(values["U"],".1003160")
            assert not below(values["U"],".1003159")
            assert below(values["U_minus_Jcap"],".004303")
            assert not below(values["U_minus_Jcap"],".004302")
            print('U < .1003159 and U-Jcap < .004302 fail actual directed tests')
    assert len(rows)==5 and len(set(row["e"] for row in rows))==5
    with (HERE/"bounds.csv").open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    # Compare even at .675 against every available translated finite trial band.
    # The earlier E formula only records a high-precision row at four of the five points.
    E = HERE.parents[1]/'E'
    bands=[(E/'translated/certified-segments.csv','e'),
           (E/'active-goal/lower/primary-bounds.csv','e'),
           (E/'active-goal/strong-lower/segments.csv','L')]
    for path,column in bands:
        with path.open() as source:
            bottom=min(Decimal(r[column]) for r in csv.DictReader(source))
        assert bottom > max(map(Decimal,DEPTHS)),(path,bottom)
    with (E/'active-goal/comparison/table.csv').open() as old:
        archived={Decimal(r['depth']):r for r in csv.DictReader(old) if r['depth']!='e_c'}
    present=0
    for row in rows:
        e=Decimal(row['e'])
        if e not in archived:
            assert e==Decimal('.675')
            continue
        prior=archived[e]
        present+=1
        assert prior['lower_source']=='variance gate'
        assert abs(Decimal(prior['lower'])-Decimal(row['Jcap_lo']))<Decimal('2e-22')
        assert abs(Decimal(prior['spectral_upper'])-Decimal(row['U_hi']))<Decimal('2e-22')
    assert present==4
    print('five directed rows; four archived cross-checks; translated families start above .72')


if __name__ == "__main__":
    main()
