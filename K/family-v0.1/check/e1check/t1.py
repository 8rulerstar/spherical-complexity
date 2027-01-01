"""할 일 1, 2: 정확한 L2 대 합성식 G. 인자: a rho x b. 출력: 표 한 줄씩."""
from common import *
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4]);D=setup(a,rho,x,b);eps=D['eps'];p=D['p'];R=D['R']
print('# a',a,'rho',rho,'x',x,'b',b,'eps',mp.nstr(eps,5),'R',mp.nstr(R,6),'n',mp.nstr(D['n'],6),'w',mp.nstr(D['w'],6),'T',mp.nstr(D['T'],6),'dps',mp.dps,'Euler',mp.nstr(D['la']*p-a*D['h'],3),flush=True)
pts=[('c',s) for s in('-.99','-.9','-.5','-.1','.1','.3','.6','.9')]+[('1-c',s) for s in('.1','.03','.01')]+[('r',s) for s in('30','10','3','1','.3')]
for kind,s in pts:
    if kind=='c':c=mpf(s)
    elif kind=='1-c':c=1-mpf(s)
    else:c=1-mpf(s)/R
    if not -1<c<1:continue
    q=p+eps*c;v=L2(D,q);g=G(c,D)
    print(a,rho,x,b,kind,s,'c',mp.nstr(c,8),'r',mp.nstr((1-c)*R,5),'L2',mp.nstr(v,9),'G',mp.nstr(g,9),'diff',mp.nstr(v-g,4),'diff/eps',mp.nstr((v-g)/eps,4),flush=True)
