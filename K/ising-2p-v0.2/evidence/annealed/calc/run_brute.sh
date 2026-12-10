#!/bin/sh
# name: brute_<c>; ends when the N loop finishes. usage: sh run_brute.sh c
c=$1; L=../logs/brute_c$c.log; : > $L
for N in 8 10 12 14 16; do
  S=2000; [ $N -ge 14 ] && S=600; [ $N -ge 16 ] && S=300
  ${PYTHON:-python3} brute.py $c $N $S $N >> $L 2>&1
done
echo DONE >> $L
