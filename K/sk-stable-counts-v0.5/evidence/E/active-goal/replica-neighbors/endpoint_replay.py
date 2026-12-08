"""Independent finite-path and real half-line integration at the printed endpoint trials."""
from trials import *
from math import pi, log1p
from tree_replay import H
from scipy.integrate import quad
from scipy.special import erf
rows=list(csv.DictReader((D/'ground-ceiling'/'trial-22.csv').open()))
cases=[
 [0.76,5.30596,.943349,.986079,.072327,.013496,.351002,.537821,.036202,.000340615,.50509,2.095],
 [.762,7.42227,.970560,.988491,.047981,.010006,.235377,.421557,.01610,.000234840,.523831,2.40642],
 [.763,14.22215,.99210435,.992379,.024758,.006167,.09965,.2711,.00445,.0000801,.568,2.845]]
for e,B,Q,scale,shape,ofs,lo,hi,theta,p0,eta,zr in cases:
    qs=[0.];cs=[]
    for row in rows:
        l,r=float(row['q_left']),float(row['q_right'])
        if l<Q:
            right=min(r,Q);qs.append(right)
            cs.append(float(row['gamma'])*(scale+shape*((l+right)/2-.65))+ofs)
    qs=np.array(qs);cs=np.array(cs);U=Trial(e,den=250,path=(B,qs,cs));K=2.001
    det=B*B*(1-Q)**2/4-B*np.dot(cs,np.diff(qs**2))/4-B*e
    pressure=U.rec(0.,0.)+det
    row=theta*zr*zr+2*zr*np.exp(-zr*zr/2)/np.sqrt(2*pi)+2*(1-zr*zr)*ndtr(-zr)+.0001
    sag=2*np.sqrt(H(.0001)+.0001*np.log(201))+.0001
    drift=16*((np.sqrt(row)+sag)/.99)**2*theta*p0*p0/(eta*lo)**2
    noise=1.0001*theta/row*ndtr(-(1-eta)*lo/(4*np.sqrt(p0*(1-p0)*row)))
    credit=theta*(H(p0)-2*B*p0*(hi+K*p0))-H(drift+noise)
    small=0.;Rich=pressure-credit
    if e==.76:
        k=8;b=B/8;L=.211420;f=.0002521662;z=.0008504641
        g=2*(f-f*f/L)
        Rich=U.rec(z,b,k)+det-k*f*np.log(z)-2*comb(k,2)*g*b*b*(1-g-Q)
        Rich+=k*(f*np.log(f/L)-f+(2*b*K+1/(2*(1-f/L)))*f*f/L)-credit+4*K*k*b*theta*p0*f/L
        v=.2789214;ell=1.3803347;s=.7965575;m=2*e;d=2-m;gam=-v*v/(2*(1+v)*d);abase=1-2*gam
        fun=lambda x:np.exp(-abase*x*x/2+ell*x-s*np.exp(-2*b*x))/np.sqrt(2*pi)
        small=np.log(2*quad(fun,0,14,epsabs=8e-14)[0])-ell*m+m*m/4-gam*(m*m+d*(1+v))-(log1p(v)-v+v*v/2)/2+s*L
    print(e,'FFT scalar',pressure,'decoder debit',credit,'strong rich',Rich,'direct Laplace-deficient',small)
    reported={.76:.025233671680,.762:.013000876316,.763:.003560241863}[e]
    assert reported-3.1e-9<Rich<reported
