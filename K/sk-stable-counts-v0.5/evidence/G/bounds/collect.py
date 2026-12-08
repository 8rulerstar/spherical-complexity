"""Collect directed point intervals. No interpolation of quantitative bounds."""
import csv
from decimal import Decimal as D
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUN = HERE.parent.parent

def load(path):
    with (RUN / path).open() as stream:
        return list(csv.DictReader(stream))

points = {}
for row in load('E/active-goal/comparison/table.csv'):
    if row['depth'] == 'e_c':
        key = (D(row['e_lo']) + D(row['e_hi'])) / 2
    else:
        key = D(row['depth'])
    points[key] = (row['e_lo'],row['e_hi'],row['lower'],row['upper'],row['lower_source'],row['upper_source'])
for row in load('F/comparison.csv'):
    key=D(row['e'])
    bounds=(row['typical_lower_floor'],row['typical_upper_ceiling'])
    if key in points:
        assert D(points[key][2]) <= D(bounds[0]) <= D(bounds[1]) <= D(points[key][3])
    points[key]=(str(key),str(key),*bounds,'F finite field and Rayleigh gate','F shared band')
with (HERE/'plot-bounds.csv').open('w') as stream:
    out=csv.writer(stream);out.writerow(('e','e_lo','e_hi','lower','upper','lower_source','upper_source'))
    for k,v in sorted(points.items()):
        assert D(v[0])<=k<=D(v[1]) and 0<=D(v[2])<=D(v[3]);out.writerow((k,*v))
assert all(D(k) in points for k in ('.675','.68','.69','.70','.72','.74','.75','.755','.7578','.76317'))
print(len(points),'directed point brackets; 5 F rows; no interpolation')
