#!/bin/bash
# Process B restart (16:03, after A[l,k] cache fix). (0.9,3) N<=2000 already in log; N=4000 rerun with new seed.
cd "$(dirname "$0")"; PY=python3; L=../logs/B_sparse.tsv
M=greedy,random,glauber,reluctant
$PY sim.py sp 0.9 3 sparse 200 4000 6 4 $M 344 >> $L
for cp in "0.9 4" "0.8 6"; do set -- $cp
  $PY sim.py sp $1 $2 sparse 200 500 40 5 $M 31 >> $L
  $PY sim.py sp $1 $2 sparse 200 1000 20 5 $M 32 >> $L
  $PY sim.py sp $1 $2 sparse 200 2000 10 5 $M 33 >> $L
  $PY sim.py sp $1 $2 sparse 200 4000 6 4 $M 34 >> $L
done
for cp in "0.9 3" "0.9 4" "0.8 6"; do set -- $cp
  for d in 25 50 100 400; do $PY sim.py dscan $1 $2 sparse $d 1000 10 5 greedy,random,reluctant 41 >> $L; done
done
$PY sim.py spsmall 0.9 3 sparse 200 200 40 5 $M 51 >> $L
$PY sim.py spsmall 0.9 3 sparse 200 400 20 5 $M 52 >> $L
$PY sim.py spsmall 0.9 3 sparse 200 800 8 5 $M 53 >> $L
$PY sim.py spsmall 0.9 4 sparse 200 60 40 5 $M 54 >> $L
$PY sim.py spsmall 0.9 4 sparse 200 100 20 5 $M 55 >> $L
echo "# DONE B" >> $L
