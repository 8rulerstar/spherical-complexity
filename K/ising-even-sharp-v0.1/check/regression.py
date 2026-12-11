"""Opposite signs survive even when the product underflows to signed zero."""
from iv import IV, Phi2
if not __debug__: raise SystemExit("Enable assertions")
for h in (1e-200,-1e-200):
    b=Phi2(IV(h),IV(-h),IV(0))
    assert b.lo <= .25 <= b.hi and b.hi-b.lo<1e-12, b
print("PASS: independent opposite-sign Gaussian tails")
