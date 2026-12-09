#!/bin/bash
# Process A (restart 16:03 after A[l,k] cache fix; N<=2000 SK already in log): exact models. SK (c=1) N=500..4000, then (0.9,3) dense N=200,400,800. Ends when all lines done.
cd "$(dirname "$0")"; PY=python3; L=../logs/A_exact.tsv
M=greedy,random,glauber,reluctant



$PY sim.py sk 1.0 2 none 0 4000 6 4 $M 144 >> $L
$PY sim.py d3 0.9 3 dense 0 200 40 5 $M 21 >> $L
$PY sim.py d3 0.9 3 dense 0 400 20 5 $M 22 >> $L
$PY sim.py d3 0.9 3 dense 0 800 8 5 $M 23 >> $L
$PY sim.py d4 0.9 4 dense 0 60 40 5 $M 24 >> $L
$PY sim.py d4 0.9 4 dense 0 100 20 5 $M 25 >> $L
echo "# DONE A" >> $L
