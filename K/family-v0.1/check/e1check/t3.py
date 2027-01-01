"""할 일 3: 끝 (c -> -1, r -> 0) 과 c = 0 근처. 인자: a rho x b"""
from common import *
a=int(sys.argv[1]);rho=sys.argv[2];x=sys.argv[3];b=int(sys.argv[4]);D=setup(a,rho,x,b);eps=D['eps'];p=D['p'];R=D['R'];w=D['w']
tag='%s %s %s %d'%(a,rho,x,b)
print('#',tag,'eps',mp.nstr(eps,5),'n',mp.nstr(D['n'],6),'w',mp.nstr(w,8),flush=True)
for d in('1e-2','1e-3','1e-4','1e-6','1e-9'):
    c=-1+mpf(d);v=L2(D,p+eps*c);g=G(c,D)
    print(tag,'END-1 1+c',d,'L2',mp.nstr(v,9),'G',mp.nstr(g,9),'diff/eps',mp.nstr((v-g)/eps,5),'L2-log(1-c^2)/2-w/4',mp.nstr(v-log(1-c*c)/2-w/4,5),flush=True)
for r in('.1','.01','.001','1e-5'):
    c=1-mpf(r)/R;v=L2(D,p+eps*c);g=G(c,D)
    print(tag,'END+1 r',r,'L2',mp.nstr(v,9),'G',mp.nstr(g,9),'diff/eps',mp.nstr((v-g)/eps,5),flush=True)
for c in('1e-3','-1e-3','1e-2','-1e-2'):
    c=mpf(c);v=L2(D,p+eps*c)
    print(tag,'ZERO c',mp.nstr(c,3),'L2/c^2',mp.nstr(v/c**2,10),'-(1-w)/2',mp.nstr(-(1-w)/2,10),'(L2/c^2+(1-w)/2)/eps',mp.nstr((v/c**2+(1-w)/2)/eps,6),flush=True)
