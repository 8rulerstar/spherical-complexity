#!/bin/sh
# rv_p3s9 gated runner; ends after last test
S=<scratchpad>/rv_p3s9; PY=<venv>/bin/python3
PK=<evidence>/odd-p-trunc/calc/cont
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd $S
gate(){ while :; do n=$(ps -Ao command | grep -E '^(/opt/homebrew/.*/Python|<venv>/bin/python3) ' | grep -vc grep); l=$(sysctl -n vm.loadavg | awk '{print $2}'); if [ "$n" -le 6 ] && [ "$(echo "$l < 8" | bc)" = 1 ]; then break; fi; sleep 10; done; }
t(){ name=$1; shift; gate; echo "== $name start $(date +%T)"; timeout 290 "$@" > logs/$name.log 2>&1; echo "== $name exit $? $(date +%T)"; }
t qa_orig $PY -u calc/qa_ranges.py
t qa_bad $PY -u calc/qa_bad.py
t d_right $PY -u calc/d_right.py 0.05
t d_right_bad $PY -u calc/d_right_bad.py 0.05
t cond_e $PY -u calc/cond_e.py 1.175 1e-5 0.12 240
t cond_e_noA2 $PY -u calc/cond_e_noA2.py 1.175 1e-5 0.12 240
t cond_e_tight $PY -u calc/cond_e_tight.py 1.175 1e-5 0.12 240
t cn3_chk env OUT=$S/logs/cn3_rep $PY -u calc/cn3_chk.py -0.70 2e-3 0.3
t cf3_above $PY -u $PK/cf3.py 0.69 0.695 2 0.01 1
echo ALLDONE
