"""Finite-p uniform upper certificate; derivation in FINITE.md."""
import s6_compact as sc
from s6_compact import IV,Jet,iv,np,os
import hashlib
from pathlib import Path
K=3
assert K==3
inv=IV(0.,2.**(-K))
fuzz=IV(0.,2.**(-300))
def power(Q):
    # q^(p-2) and coefficient enclosures through 4 derivatives on [0,31/32].
    if Q.nv==2:
        # Freeze external power parameters at their target values for the Taylor path.
        return Jet.const(IV(0,pcap),2,Q.K)
    return Jet([IV(0,8*__import__("math").comb(6,n))*(Q.c[0]**(6-n)) for n in range(5)],1,4)
def cap(t):
    m=iv.phi(t)/iv.Phi(t)
    u=t+m
    return IV(0,np.minimum(2.**-12,(u/m*inv/(1-2*inv)).hi))
def data(T,kind):
    m,u,r,e,J=sc.base(T,kind)
    R=1-delta
    if kind=='low': j=T._lift(1-3*delta)
    elif kind=='axis':j=u
    else:j=(1+r*R)/iv.sqrt(R)
    return m,u,r,j,R
def upper(T,Q,kind,points=None):
    m,u,r,j,R=data(T,kind)
    h=j*R/(1+r*R)
    if points is None:
        k=m*(u.sqr()-(1-r))
        D=(u-1)/m-1
        bsum=-(1-r)*r*h+.5*k*(h.sqr()-r)
        F=(D*bsum-h*(1-r))/(1+r*D)
    val=-2*T.Phi().log()
    B=L=0
    P=power(Q)
    if Q.nv==2: P=Jet.const(IV(0,capq),2,Q.K)
    for i,s in enumerate((1.,-1.)):
        a=Q*s
        corr=a*(R+P*delta)
        w=(1+a)*.5
        Y=T+(h-m*R)*a+F*a.sqr() if points is None else T._lift(IV(points[i]))
        p=Jet.Phi2(Y,Y,corr)
        b=Y.phi()*(Y*((1-corr)/(1+corr)).sqrt()).Phi()/p
        B=B+w*b
        L=L+w*(s-Q)*b
        val=val+w*(p.log()-(1+a).log()+2*b*(T-Y)-(b-m).sqr()-corr*b.sqr())
    dB=B-m
    V=-Q*(Q*j+2*L)/(1+Q.sqr())
    W=Q*(j+V-2*B)
    Z=Q*B+L
    # omit negative -delta*P*L²/(1-q²); replace delta*(p-2)^2/p by upper envelope
    return (val+.5*R*(V.sqr()+(Q*(j+V)+2*L).sqr())+
        delta*L.sqr()/(1-Q.sqr())+delta*inv*V.sqr()+2*delta*(1-2*inv)*V*dB+
        (u-1+3*delta)/m*dB.sqr()+delta*P*(inv*W.sqr()+2*W*Z)+
        delta*power(Q)*Z.sqr())
old=sc.bound
def bound(box,kind,near,Q0):
    global delta,pcap,capq
    q=IV(box[:,3]); capq=(q**6).hi; pcap=np.where(q.hi<=.875,(8*(q**6)).hi,16.0)
    delta=cap(IV(box[:,0],box[:,1]))
    assert np.all(delta.hi<.001)
    return old(box,kind,near,Q0)
def curvature(t,kind):
    m,u,r,j,R=data(Jet.const(t,1,0),kind)
    z=r*R
    return ((1-z)*(R*j.sqr()-(1+z).sqr())/(2*(1+z))).c[0]
sc.finite_c2=curvature
sc.bound=bound
sc.U=upper
if __name__=="__main__":
    print("K",K,hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),flush=True)
    raise SystemExit(sc.main())
