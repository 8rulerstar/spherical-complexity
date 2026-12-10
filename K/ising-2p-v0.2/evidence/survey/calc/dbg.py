import sys; sys.path.insert(0,sys.argv[1])
from ising_mix import *
for c in (0.999,0.99,0.9):
  for e in (0.3,0.5,0.6,0.67,0.7,0.75):
    r,S=opt(e,c,3); print(c,e,round(r,5),round(S,5),round(D(e,c,3),5), 'r/2e',round(r/(2*e),4))
