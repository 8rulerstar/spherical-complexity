# Validates fields in sim.py: H(x^(i)) - H(x) == -2 h_i by direct energy evaluation, and that run() ends at a local max.
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np, math, itertools
import sim
def H_direct(kind,x,A,c,p,E,w,T3,T4,N):
    H=math.sqrt(c)*sum(A[i,j]*x[i]*x[j] for i in range(N) for j in range(i+1,N))
    if kind=='sparse': H+=sum(w[e]*np.prod(x[E[e]]) for e in range(E.shape[0]))
    if kind=='dense3':
        b=math.sqrt(3*(1-c))/N; H+=b*sum(T3[i,j,k]*x[i]*x[j]*x[k] for i,j,k in itertools.combinations(range(N),3))
    if kind=='dense4':
        b=math.sqrt(12*(1-c))/N**1.5; H+=b*sum(T4[i,j,k,l]*x[i]*x[j]*x[k]*x[l] for i,j,k,l in itertools.combinations(range(N),4))
    return H
N=14; c=0.7; rng=np.random.default_rng(0)
for kind,p in (('sparse',3),('sparse',6),('dense3',3),('dense4',4)):
    sim.seed(5); A=sim.gen_A(N); E=np.zeros((1,p),np.int64); w=np.zeros(1); ptr=np.zeros(2,np.int64); inc=np.zeros(1,np.int64)
    T3=np.zeros((1,1,1),np.float32); T4=np.zeros((1,1,1,1),np.float32); scp=0.0; kc=0
    if kind=='sparse': M=40; E,ptr,inc=sim.gen_sparse(N,p,M); w=rng.normal(size=M)
    if kind=='dense3': kc=1; T3=sim.gen_dense3(N); scp=math.sqrt(3*(1-c))/N/2
    if kind=='dense4': kc=2; T4=sim.gen_dense4(N); scp=math.sqrt(12*(1-c))/N**1.5/6
    x=np.where(rng.random(N)<.5,-1.,1.)
    h2,hp=sim.fields_exact(kc,x,A,math.sqrt(c),E,w,ptr,inc,T3,T4,scp); h=h2+hp
    H0=H_direct(kind,x,A,c,p,E,w,T3,T4,N); err=0
    for i in range(N):
        y=x.copy(); y[i]=-y[i]; err=max(err,abs(H_direct(kind,y,A,c,p,E,w,T3,T4,N)-H0+2*h[i]))
    ep=abs(h2.sum()/2+hp.sum()/p-H0)
    for mo in range(4):
        z=x.copy(); nf,_=sim.run(mo,kc,z,A,math.sqrt(c),E,w,ptr,inc,T3,T4,scp,10**6)
        g2,gp=sim.fields_exact(kc,z,A,math.sqrt(c),E,w,ptr,inc,T3,T4,scp); g=g2+gp
        Hz=H_direct(kind,z,A,c,p,E,w,T3,T4,N)
        lm=all(H_direct(kind,np.where(np.arange(N)==i,-z,z),A,c,p,E,w,T3,T4,N)<=Hz+1e-12 for i in range(N))
        print(kind,'mode',mo,'flips',nf,'localmax',lm,'minh',round(g.min(),6),'H',round(Hz,6),'>=H0',Hz>=H0)
    print(kind,'max|dH+2h|',err,'|H-(sum h2/2+sum hp/p)|',ep,flush=True)
