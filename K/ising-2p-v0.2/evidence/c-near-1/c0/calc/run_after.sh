#!/bin/zsh
# job name: c0-after ; waits for c0-grid (scan_c0.py grid) to end, then runs sequentially (one python at a time):
#   p=3 table (11 c) -> c-bisection for p=4 on [0.55,0.6]. Ends when both finish.
# Each python start waits until (#MacOS/Python < 3) and (1-min load < 8).
cd <evidence>/c-near-1/c0/calc
PY=python3
gate(){ while true; do n=$(ps -axo comm | grep -c 'MacOS/Python'); l=$(sysctl -n vm.loadavg | awk '{print $2}');
  if [ $n -lt 3 ] && [ $(echo "$l < 8" | bc) -eq 1 ]; then break; fi; sleep 30; done; }
while pgrep -f "scan_c0.py grid" >/dev/null || pgrep -f run_grid.sh >/dev/null; do sleep 20; done
gate; echo "# rerun $(date +%H:%M)" >> ../logs/p3_table.log
$PY p3_table.py 0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.99 10 >> ../logs/p3_table.log 2>&1
gate; $PY scan_c0.py cbis 4 0.55 0.6 1e-6 0.002 > ../logs/cbis_p4.log 2>&1
