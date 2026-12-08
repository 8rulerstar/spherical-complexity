"""Independent floating-point re-evaluation of rational physical-mass trials."""
import csv
from pathlib import Path
from thermal_opt import trial

path = Path(__file__).parent / 'point-bounds.csv'
with path.open() as source:
    rows = list(csv.DictReader(source))
assert len(rows) == 4
for row in rows:
    if row['mesh'] != '350':
        continue
    params = [float(row[name]) for name in (
        'beta', 'q1', 'q2', 'q3', 'mass1_scaled', 'mass2_scaled', 'mass3_scaled')]
    energy = float(row['e'])
    lo, hi = float(row['trial_lo']), float(row['trial_hi'])
    estimates = [trial(params,energy,points,dx) for points,dx in ((83,.012),(127,.009))]
    assert max(estimates) - min(estimates) < 2.5e-6
    assert all(lo < value < hi for value in estimates)
    print(energy, *estimates)
