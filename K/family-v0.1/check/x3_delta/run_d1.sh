#!/bin/sh
# reproduces out_d1_*.txt ; each job < 1 min
cd "$(dirname "$0")"
PY=${PY:-python3}
for ar in "3 0.5" "4 0.6" "5 0.2" "8 0.8"; do for b in 2560 40960 1000000; do
  set -- $ar; $PY -W ignore d1_nscan.py $1 $2 $b > out_d1_$1_$2_$b.txt 2>&1 &
done; done; wait
