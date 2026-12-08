from pathlib import Path
from decimal import Decimal as D
from global_box import check,A
p=Path(__file__).parent
q='.746'
for filename in (p/'selected.txt').read_text().splitlines():
    row=(p/filename).read_text().split()
    if D(row[1])<=D(q)<=D(row[2]):keys=row[6:];break
else:raise ValueError(q)
genuine=check(q,q,keys,A('-1e-10'))
mutant=check(q,q,keys,A('-.0005'))
assert genuine[0] and not mutant[0]
print('true and altered targets on the same q and planes:',genuine,mutant)
