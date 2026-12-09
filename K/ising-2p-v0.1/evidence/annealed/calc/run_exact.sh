#!/bin/sh
# name: exact_finite; ends after the 4 runs below. (Used 2026-12-09; psi/trend were run as separate processes.)
# Note: exact_small_c*.log were produced by the first (untilted) log_cdf_sum; at N<=16 it agrees with the tilted one (N=16,u=0.5,1.0,1.5 identical to 6 digits).
P=${PYTHON:-python3}
$P exact_finite.py small 0.5 > ../logs/exact_small_c0.5.log 2>&1
$P exact_finite.py small 0.9 > ../logs/exact_small_c0.9.log 2>&1
$P exact_finite.py psi > ../logs/psi.log 2>&1
$P exact_finite.py trend 0.5 3 > ../logs/trend_c0.5_p3.log 2>&1
