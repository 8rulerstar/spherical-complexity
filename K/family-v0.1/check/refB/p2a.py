import sys
from c2lib import *
a,rho,b=int(sys.argv[1]),sys.argv[2],int(sys.argv[3]); dps=int(sys.argv[4]) if len(sys.argv)>4 else 150
mp.dps=dps
xi=Fam(a,rho,b); w0,ua=wconst(a)
eT0,en9=branch_pts(xi)
cs=[mpf(x) for x in ['-.999999','-.99','-.9','-.75','-.5','-.25','-.1','.1','.25','.4','.5','.6','.7','.8','.9','.95','.98','.99','.995','.999','.9999','.99999','.9999999']]
for lab,e in [('T0+',eT0*(1+mpf(10)**-6)),('mid',(eT0+en9)/2),('n.9',en9)]:
    D=data(xi,1-e); R=D['R']; n=D['n']; w=D['t']**2*D['v']
    r1=one_c(xi,D); r2=pair_T(xi,D)-D['T']
    mxL=-10; mxd=0; mxcl=0; out=[]; mxo=-10
    for c in cs+[1-mpf(j)/R for j in ['.3','1','2','3','5','8'] if mpf(j)/R<1.9]:
        L=L2_direct(xi,D,c); G=Gfun(c,R,n,w)
        if abs(c)>=mpf('.25'): mxo=max(mxo,L)
        mxL=max(mxL,L); mxd=max(mxd,abs(L-G)*R)
        if c in cs[::4]: mxcl=max(mxcl,abs(L-L2_closed(xi,D,c)))
    L0=L2_direct(xi,D,mpf(0)); hh=mpf(10)**-12
    Lpp=(L2_direct(xi,D,hh)-2*L0+L2_direct(xi,D,-hh))/hh**2
    Lend=L2_direct(xi,D,1-mpf(10)**-9)
    print(a,rho,b,lab,'R=%s n=%s T=%s | c(h,la)=%s pairT-T=%s L2(0)=%s | max L2=%s  max_{|c|>=1/4}=%s  R*max|L2-G|=%s  closed-direct=%s | L2pp(0)+(1-w)=%s [x R: %s]  1-w=%s | L2(1-)=%s  -om-T=%s  -om(n)=%s'%tuple(mp.nstr(x,4) for x in (R,n,D['T'],r1,r2,L0,mxL,mxo,mxd,mxcl,Lpp+1-w,(Lpp+1-w)*R,1-w,Lend,-om(n)-D['T'],-om(n))))
