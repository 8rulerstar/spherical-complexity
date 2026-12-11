"""Verify the binary tree accounting of each mode, using the recorded partitions."""
from pathlib import Path
import math
P=Path(__file__).resolve().parents[1]/'logs'
if not __debug__:raise SystemExit('enable assertions')
def inspect(name,near,seq,h):
 lines=(P/(name+'.log')).read_text().splitlines()
 assert lines.pop()=='PASS'
 data=[s.split() for s in lines]
 passed=excluded=0
 for orig in seq:
  mode=orig%3
  lo=1 if orig in (2,3,4) else 15/32
  hi=(8 if near else (1 if orig in (0,1) else h))
  remaining=math.ceil((hi-lo)*16)*16*(4 if near else 28)
  n0=e0=depth=0
  while remaining:
   tag,b,d,n,e,r,g,_=data.pop(0)
   n,e,r=map(int,(n,e,r))
   assert (int(tag),b,int(d))==(mode,str(near),depth)
   assert float(g)<0 and r%2==0 and n>=n0 and e>=e0
   assert n-n0+e-e0+r//2==remaining,(name,mode,remaining,n,e,r)
   n0,e0,remaining=n,e,r;depth+=1
  passed+=n;excluded+=e
 assert not data
 print(name,passed,excluded)
 return passed,excluded
runs=[]
for band,top in [('wide',5.5),('band',6.5)]:
 runs.append(inspect(band+'-near',True,(0,1,2),8))
 runs.append(inspect(band+'-mid',False,(2,4,1,0,3),top))
assert runs==[(22693,17462),(80598,78910),(12588,21108),(64903,100622)]
print('totals',*map(sum,zip(*runs)))
print('PASS')
