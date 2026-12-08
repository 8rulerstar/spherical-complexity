from repair import *
from concurrent.futures import ProcessPoolExecutor
P=Path(__file__).parent
def at(arg):
    q,x,y=arg;env=data(82)
    tt,vv=plane(q,x,y,np.zeros(degree+2),env)
    target=np.r_[np.zeros(degree),x,y]
    def obj(t):
        h,g=calc(t,q,env,True);return h-t@target,g-target
    out=minimize(obj,tt,jac=True,method='BFGS',options={'maxiter':120,'gtol':1e-10})
    if obj(out.x)[0]<obj(tt)[0]:tt=out.x;vv=calc(tt,q,env)
    tx=[f'{v:.14g}' for v in raw(tt,env)]
    z=cert(tx,vv)
    return ' '.join(map(str,[x,y,*tx,*vv])),z
if __name__=='__main__':
    q0,x0,y0=np.loadtxt(P/'full-0.75805-96.txt',usecols=(0,2,3),unpack=True)
    pts=[]
    for q in [.92250,.92290,.9234,.9240,.9245,.925]:
        x=np.interp(q,q0,x0);y=np.interp(q,q0,y0)
        for dx,dy in [(0,0),(-.0007,.0016),(.0007,-.0016)]:
            pts.append((q,x+dx,y+dy))
    pts.append((.9229,.10994,.71185))
    with ProcessPoolExecutor(3) as pool:out=list(pool.map(at,pts))
    tag='dense923';(P/f'planes-{tag}.txt').write_text('\n'.join(k for k,z in out)+'\n')
    (P/f'integrals-{tag}.txt').write_text('\n'.join(' '.join(map(str,[i,*z])) for i,(k,z) in enumerate(out))+'\n')
    en='.75805';nm='part-0.9225-0.9250.log';row=(P/nm).read_text().split();lo,hi=row[1:3]
    z=upper.check(lo,hi,row[6:]+[tag],R('-1e-10'),350000,R('.00010'))
    print('dense',z,flush=True)
    if z[0]:
        (P/f'extra-{en}-{lo}-{hi}.txt').write_text(tag+'\n')
        (P/f'primary-{en}-{nm}').write_text(f'{lo} {hi} {z[2]}\n')
