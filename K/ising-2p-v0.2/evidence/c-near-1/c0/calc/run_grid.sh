#!/bin/zsh
# job name: c0-grid ; ends when p=4,5,6 grids finish (one python process at a time)
cd <evidence>/c-near-1/c0/calc
CS=0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.99
for p in 4 6 5; do
  python3 scan_c0.py grid $p $CS 25 0.002 > ../logs/grid_p$p.log 2>&1
done
