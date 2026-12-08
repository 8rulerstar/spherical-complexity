"""Continue the shared upper spectral-band enclosure above .758."""
from fractions import Fraction as F
from flint import arb as A
from uniform import cover, certified_gain, saddle, point

start,end=F('.758'),F('.760')
count=16
leaves=0
for j in range(count):
    left,right=[start+(end-start)*i/count for i in (j,j+1)]
    leaves+=cover(left,right)
witness=certified_gain(saddle(point(start)),A('.653'),A('.335'),A('.484'),A('.0006'))
assert witness<A('.0006')
print('shifted .0006 fails at .758',witness)
assert leaves==3094
print('certified continuous .758 through .760',count,'slabs',leaves,'leaves')
