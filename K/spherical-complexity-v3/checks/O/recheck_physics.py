"""Independent numerical evaluation of the three continuous stationary reference values."""
import csv
from pathlib import Path
import numpy as np
from physics_grid import anchored, possible
from physics_continuum import polish, continuum
from physics_staircase import extrapolate

rows = list(csv.DictReader(Path(__file__).with_name("comparison.csv").open()))
starts = (.1087, .1745, .2380)
assert [float(r["E"]) for r in rows] == [1.60, 1.63, 1.66]
for row, start in zip(rows, starts):
    E = float(row["E"])
    _, shape, _ = anchored(E, [start, 5*start**3])
    shape, resid, data = polish(E, shape, 10, 60, 5)
    value, shift, _, aux = data
    refined = continuum(E, shape, 12, 80)
    finite, _ = extrapolate(E, shape, shift, aux)
    ref = float(row["FRSB_12"])
    assert possible(shape) and resid < 3e-9
    assert abs(value-ref) < 6e-13 and abs(refined-ref) < 6e-13
    assert abs(finite-value) < 1e-10
    print(f"{E:.2f}: {value:.12f}, response refinement {abs(refined-value):.2g}, finite-step extrapolation {abs(finite-value):.2g}")
