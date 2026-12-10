from finite import *
def run(lo,hi,n,mq,qn):
    T0=np.linspace(lo,hi,n+1); Q0=np.linspace(0,qn,mq+1)
    a,c=np.meshgrid(T0[:-1],Q0[:-1]); b,d=np.meshgrid(T0[1:],Q0[1:])
    T=Jet.const(IV(a.ravel(),b.ravel()),1,4)
    Q=Jet.var(0,IV(c.ravel(),d.ravel()),1,4)
    M=T.phi()/T.Phi(); u=T+M;r=M*u
    # rho in [1/(2u²),1], j in [0,u], rho*j<=1+rho*r
    loR=(.5/u.c[0].sqr()).lo
    R=IV(loR,1.); de=1-R
    J=IV(0,u.c[0].hi); RJ=IV(0,(1+r.c[0]).hi)
    A=IV(-M.c[0].hi,1.)
    P=power(Q)
    B=C=0; val=-2*T.Phi().log()
    for s in [1.,-1.]:
        a=s*Q; w=(1+a)*.5
        corr=a*(R+de*P)
        Y=T+a*A
        p=Jet.Phi2(Y,Y,corr)
        b=Y.phi()*(Y*((1-corr)/(1+corr)).sqrt()).Phi()/p
        B=B+w*b; C=C+w*(s-Q)*b
        val=val+w*(p.log()+2*b*(T-Y)-(b-M).sqr()-corr*b.sqr())
    D=B-M; W=Q/(1+Q.sqr()); V=-Q*W*J
    Z=Q*B*(1-2*inv)+C
    val=val+2*RJ*W*C+2*R*C.sqr()+de*(1-P)*C.sqr()/(1-Q.sqr())+2*de*(1-2*inv)*V*D+u/M*D.sqr()+de*P*2*W*J*Z+de*power(Q)*Z.sqr()
    z=val.c[4].hi.reshape(mq,n)
    print('t q',lo,hi,n,mq,qn,'worst',z.max(),'fail',np.sum(~(z<1/12)),'by_t',z.max(axis=0)[::max(n//16,1)],flush=True)
    if not (z<1/12).all():sys.exit(1)
import sys
import finite,jet
print("K",K,"argv",sys.argv[1:])
for f in [__file__,finite.__file__,sc.__file__,iv.__file__,jet.__file__]:print(Path(f).name,hashlib.sha256(Path(f).read_bytes()).hexdigest())
run(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))
