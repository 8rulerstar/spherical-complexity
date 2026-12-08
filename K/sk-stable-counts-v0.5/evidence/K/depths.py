"""Independent floating integration and an exact decimal audit of the archived interval chain.

Run with Python, NumPy/SciPy, and assertions enabled. This program imports no
other verifier. Its quadrature is a numerical cross-check on the supplied
directed enclosures. The decimal chain check uses the certified endpoints.
"""
import csv
from decimal import Decimal as D
import json
from math import exp, inf, log, pi, sqrt
from pathlib import Path
import re

from scipy.integrate import quad
from scipy.optimize import brentq


PACKAGE = Path(__file__).resolve().parents[2]
EVIDENCE = PACKAGE / "evidence" / "E"
ACTIVE = EVIDENCE / "active-goal"


def one_state(energy, interval, coordinate, shape, diagonal=0.0, residual=1.0):
    """Calibrate the linear tilt by the mean, then directly integrate its entropy cost."""
    mean = 2 * energy
    left, right = interval

    def integrate(linear, statistic):
        def integrand(h):
            exponent = linear * coordinate(h) + shape(h)
            return statistic(h, exponent) * exp(exponent - (h-energy)**2 / 2) / sqrt(2*pi)
        return quad(integrand, left, right, epsabs=2e-13, epsrel=2e-13, limit=150)[0]

    mean_residual = lambda linear: integrate(linear, lambda h, _: h-mean)
    linear = brentq(mean_residual, -3, 3, xtol=1e-14)
    partition = integrate(linear, lambda h, exponent: 1)
    assert partition > 0 and abs(mean_residual(linear)) / partition < 1e-13
    log_tilt = integrate(linear, lambda h, exponent: exponent) / partition
    jacobi_cost = diagonal**2/4 + (residual - 1 - log(residual))/2
    return log(2) - energy**2/2 + log(partition) - log_tilt - jacobi_cost


def logged_ball(path):
    """Take the outward decimal endpoints printed around the one-state rate."""
    center, radius = map(D, re.search(r"\bJ[= ]\[([.0-9]+) \+/- ([.0-9e-]+)\]",
                                      path.read_text()).groups())
    return center-radius, center+radius


def lower_test(direct_value, ball, floor):
    return D(str(direct_value)) > floor and ball[0] > floor


def check_depths():
    e = .75
    margin = .001
    def quartic(h):
        return -.3549*h**2 - .025*((h-margin-2.3)**2 - 1.82)**2
    j75 = one_state(e, (margin, inf), lambda h: h, quartic)
    shape_dir = ACTIVE / "e758-frame" / "shape-proof"
    data = json.loads((shape_dir / "law.json").read_text())
    base = float(data["e"])
    coefficients = [float(c) for c in data["coeffs"]]

    def translated_j(energy):
        shift = 2 * (energy-base)
        support = (float(data["b"]) + shift, float(data["L"]) + shift)
        coordinate = lambda h: (h-2*energy)/.7
        def polynomial(h):
            t = coordinate(h)
            return sum(c*t**j for j,c in enumerate(coefficients, 2))
        return one_state(energy, support, coordinate, polynomial,
                         float(data["a"]), float(data["tau"]))

    j758, j7578 = translated_j(base), translated_j(.7578)
    assert abs(j7578 - (j758 + base**2 - .7578**2)) < 5e-14
    b75 = logged_ball(ACTIVE / "strong-lower-audit" / "check.log")
    b758 = logged_ball(shape_dir / "single.log")
    change = D(".758")**2 - D(".7578")**2
    b7578 = tuple(endpoint + change for endpoint in b758)
    for energy, value, ball, good, bad in [
        (".75",j75,b75,".01029223657",".01029223660"),
        (".758",j758,b758,".00260388866",".00260388868"),
        (".7578",j7578,b7578,".00290704866",".00290704868"),
    ]:
        assert ball[0] < D(str(value)) < ball[1], (energy, value, ball)
        assert lower_test(value, ball, D(good))
        assert not lower_test(value, ball, D(bad)) and ball[1] < D(bad)
        print(f"e={energy} independent J={value:.15f} inside {ball}; "
              f"computed floor {good} PASS, shifted floor {bad} FAIL.")


def covers(rows, start, stop):
    """Closed intervals, sorted by their left endpoints, can meet at one point."""
    edge = start
    for left, right, _, bound in sorted(rows):
        if bound <= 0 or right < left or left > edge:
            return False
        edge = max(edge, right)
    return edge >= stop


def check_chain():
    with (EVIDENCE / "translated" / "certified-segments.csv").open() as f:
        endpoints = {r["side"]:r for r in csv.DictReader(f) if r["family"]=="VI"}
    assert set(endpoints)=={"left","right"}
    first, last = endpoints["left"], endpoints["right"]
    records = [(D(first["e"]), D(last["e"]), D(last["e"]), D(last["J_lo"]))]
    with (ACTIVE / "strong-lower" / "segments.csv").open() as f:
        selected = [r for r in csv.DictReader(f) if r["family"]=="4"]
    assert len(selected)==1
    row = selected[0]
    records.append(tuple(D(row[k]) for k in ("L","R","R","J_R_lo")))
    for theorem, log_path in [
        ("deep-center", "deep-lower/single.log"),
        ("deeper-center", "deeper-gate/p757/single.log"),
        ("polynomial-center", "deeper-gate/polynomial/single.log"),
    ]:
        source = (ACTIVE / theorem / "PROOF.md").read_text()
        limits = re.search(r"e\\in\[([.\d]+),([.\d]+)\]", source)
        assert limits, theorem
        left, right = map(D,limits.groups())
        records.append((left, right, right, logged_ball(ACTIVE / log_path)[0]))

    body = (PACKAGE / "sections" / "bounds-physics.tex").read_text()
    rows = [tuple(map(D, r)) for r in re.findall(
        r"^\$\[([.\d]+),([.\d]+)\]\$\s*& ([.\d]+)\s*& ([.\d]+)", body, re.M)]
    assert len(rows) == len(records) == 5
    for printed, record in zip(rows, records):
        assert printed[:3] == record[:3] and 0 < printed[3] < record[3], (printed, record)
        left, right, reference, bound = printed
        assert left <= right == reference  # The translated lower is smallest at this endpoint.
        print(f"[{left},{right}] positive endpoint rate > {bound}; archived lower {record[3]}.")
    # The earlier cap theorem covers through the strictly larger contact depth.
    start, stop = D(".74564467728126"), D(".7578")
    assert covers(rows, start, stop)
    shortened = [row for row in rows if row[0] != D(".7528")]
    assert len(shortened) == 4 and not covers(shortened, start, stop)
    print("Closed-interval chain PASS; deleting [.7528,.755] produces a gap (FAIL).")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    check_depths()
    check_chain()
