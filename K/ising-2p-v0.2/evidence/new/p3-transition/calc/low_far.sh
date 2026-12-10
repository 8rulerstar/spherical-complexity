#!/bin/sh
# Untruncated far certificate (odd-p-trunc/calc/cont/cf3.py, read-only) on e in [0.2615,0.68] for one sign, ranges with
# q-start QA <= min cn3 prefix qA over the range (logs/cn3_low.log, logs/cn3_low_qA.npy). usage: sh low_far.sh SIGN
SG=$1; PY=<venv>/bin/python3
D=<evidence>/odd-p-trunc/calc/cont
cd $D
while read ELO EHI NS QA; do
  echo "## range $ELO $EHI NS=$NS QA=$QA sign=$SG"
  $PY -u cf3.py $ELO $EHI $NS $QA $SG || { echo "## RANGE FAILED $ELO $EHI"; }
done <<R
0.2615 0.27 20 0.039
0.27 0.30 30 0.05
0.30 0.35 30 0.105
0.35 0.40 25 0.24
0.40 0.65 100 0.26
0.65 0.67 10 0.16
0.67 0.675 4 0.10
0.675 0.68 4 0.014
R
echo "## ALL DONE sign=$SG"
