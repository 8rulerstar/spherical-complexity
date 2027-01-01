"""gapM 공통. 33-family 의 fp2/p2lib.py (와 그것이 읽는 e1check, t0end, [E] check/identities.py) 를 import 만 한다 (python -B 로 실행: 읽기 전용 폴더에 pyc 를 쓰지 않는다)."""
import sys
sys.dont_write_bytecode=True
import os as _os;_ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
R_=_ROOT
sys.path.insert(0,R_+'fp2')
from p2lib import *
from tc import near_eps,wa
from identities import K,triple,pair,cov,theta
def point(a,rho,b,tag,extra=90):
    """tag: 'T<값>' (T = 값인 가까운 가지의 점) 또는 'n<값>'."""
    X=mix(a,rho,b);mp.dps=40;eps=near_eps(X,b,'T' if tag[0]=='T' else 'n',tag[1:])
    if eps is None:return None
    return setup_eps(a,rho,b,eps,extra=extra)
