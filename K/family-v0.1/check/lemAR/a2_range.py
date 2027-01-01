"""보충 A' (AR.md 1.6): x 가 조밀 구간 밖일 때 n = m sqrt(B) 의 크기. n/x 와 n sqrt(b) 를 본다."""
import sys
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
sys.path.insert(0,_ROOT+'e1check')
from common import *
from mpmath import nstr
for a,rho in((4,'.6'),(3,'.05'),(20,'.95')):
    for b in(640,40960):
        out=[]
        for x in('.002','.01','.03','.1','.3','1','3','6'):
            D=setup(a,rho,x,b,extra=30);out.append('x %s n %s n/x %s t %s'%(x,nstr(D['n'],4),nstr(D['n']/D['x'],4),nstr(D['t'],3)))
        print('a',a,'rho',rho,'b',b,'|',' | '.join(out),flush=True)
