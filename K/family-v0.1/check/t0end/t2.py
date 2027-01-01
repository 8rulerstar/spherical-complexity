"""T = 0 인 n*(b) 훑기 (a 큰 경우). 인자: a rho"""
import sys
from tc import *
a=int(sys.argv[1]);rho=sys.argv[2];out=[]
for k in range(0,34):
    b=int(40*2**(k/2));b+=b%2   # 짝수
    X=mix(a,rho,b);e=near_eps(X,b,'T',0)
    if e is None:out.append('%d:-'%b);continue
    n,T=nT(X,e);out.append('%d:%s(R%s)'%(b,mp.nstr(n,3),mp.nstr(b*e,3)))
print(a,rho,'w',mp.nstr(wa(a),4),' '.join(out))
