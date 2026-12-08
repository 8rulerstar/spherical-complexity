"""Exact Bernstein checks for the weak-admixture maximum-contact branch by degree."""
import csv
from pathlib import Path
from time import perf_counter
from low_degree import verify

if __name__=="__main__":
    assert __debug__
    start=perf_counter()
    rows=[]
    for p in range(4,101):
        for sign in ((1,-1) if p%2 else (1,)):
            count, origin_order, endpoint_order = verify(p,sign,'max')
            assert origin_order==2 and endpoint_order==(1 if p%2 and sign==-1 else 3)
            rows.append((p,sign,count,origin_order,endpoint_order))
    assert len(rows)==145
    try:verify(12,1,'all')
    except ArithmeticError: pass
    else:raise AssertionError("Replacing the contact branch was accepted")
    with Path(__file__).with_name('maxima-degrees.csv').open('w') as f:
        w=csv.writer(f); w.writerow(['p','sign','leaves','zero_order','unit_order']);w.writerows(rows)
    print(f"p=4..100: {len(rows)} exact polynomial signs and {sum(a[2] for a in rows)} cells passed; changed p=12 branch rejected. {perf_counter()-start:.3f}s.")
