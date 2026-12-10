#!/bin/bash
# sequential single-process run of a4_scan.py (one python at a time). Output ../logs/a4_*.log
cd "$(dirname "$0")"
PY=python3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
$PY -B a4_scan.py bis 4 0.55 0.6 0.004 > ../logs/a4_bis_p4.log 2>&1
for p in 6 8 10 12; do
  $PY -B a4_scan.py scan $p 0.5,0.6,0.7,0.8,0.9,0.95,0.99 > ../logs/a4_scan_p$p.log 2>&1
done
echo done > ../logs/run_scan.done
