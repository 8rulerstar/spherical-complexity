"""Directed enclosure for the hard excess at e=.70, q=.80."""
from pathlib import Path
from decimal import Decimal as D
import csv,sys
root=Path(__file__).absolute().parent
sys.path.insert(0,str(root.parents[1]/'pair'))
from certified import calc
rows=list(csv.DictReader((root/'e070-spec.csv').open()));assert len(rows)==1
ans=calc(rows[0],640)
lo,hi=ans[5],ans[7]
assert D('-.040137905')<lo<=hi<D('-.040137895')
assert lo>D('-.04014')
print('directed actual hard excess',lo,hi)
print('same feasible lower excludes shifted claim Delta < -.04014; tightened variance also excludes scaled witness')
