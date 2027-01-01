from lib3 import *
# 탐색: Psi_eps - psi 의 크기, eps 와 1/R 에 대해
for a,rho in((3,'.5'),(5,'.2'),(5,'.1'),(4,'.6'),(8,'.8')):
    L=lim0(a,rho);w=L['w'];print('a',a,'rho',rho,'w',mp.nstr(w,6),'va/rho',mp.nstr(L['va']/mpf(rho),4))
    for b in(2560,40960,655360):
        for tgt,what in((0,'T'),(.5,'n'),(.8,'n'),(.95,'n')):
            try:D=setup(a,rho,b,tgt,what,extra=40)
            except Exception as ex:print('  fail',b,tgt,ex);continue
            if D['T']<-1e-9:continue
            eps=D['eps'];out=[]
            for kap in('-.25','-.2','.2'):
                P,Ch,Cr=dual(D,D['p']+mpf(kap)*eps);out.append('%s: Psi %s d/eps %s Ch*eps %s Cr*sqrt(eps) %s'%(kap,mp.nstr(P,4),mp.nstr((P-psi(w,mpf(kap)))/eps,4),mp.nstr(Ch*eps,4),mp.nstr(Cr*sqrt(eps),4)))
            print('  b',b,what,tgt,'n',mp.nstr(D['n'],4),'T',mp.nstr(D['T'],3),'eps',mp.nstr(eps,3),'R',mp.nstr(D['R'],4),'|',' | '.join(out),flush=True)
