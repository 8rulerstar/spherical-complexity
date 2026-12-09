#!/bin/bash
# second sequential batch (one python at a time). Output ../logs/
cd "$(dirname "$0")"
PY=python3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for p in 6 8 12; do
  $PY -B a4_scan.py scan $p 0.1,0.2,0.3,0.4 > ../logs/a4_low_p$p.log 2>&1
done
$PY -B deps_slope.py 4,6,8,12 0.3,0.6 0.002 > ../logs/deps_slope.log 2>&1
C0=../../c-near-1/c0/calc/scan_c0.py
$PY -B $C0 grid 4 0.56 10 0.004 > ../logs/grid_p4_c056.log 2>&1
$PY -B $C0 grid 6 0.5 10 0.004 > ../logs/grid_p6_c05.log 2>&1
echo done > ../logs/run_more.done
