# check 2: scan of Lone on -p<q<0 (closed form, validated in s1 against the definition; a subsample is re-evaluated by the definition here),
# inequalities of Lemmas par-out, par-in, identity par-const, and the size b^2 * max in the band.
from lib9 import *
mp.dps=160   # sigma goes down to p^b*1e-6 and H_g is computed by a difference
def limconst(a):
    Phi=lambda u: -log(u)-(1-u)-(1-u)**2/(a*u)
    lo,hi=mpf('1e-9'),mpf('0.9')
    for _ in range(60):
        mid=(lo+hi)/2
        if Phi(mid)<0: lo=mid
        else: hi=mid
    ua=findroot(Phi,(lo+hi)/2); w=(a-1)*ua
    return ua,w,-(1-w)/4*((1-ua)/ua)**2
viol=dict(out=0,inn=0,pos=0,const=0,band=0); nin=0; nev=0; worst_def=mpf(0)
print("a rho b R n | max over x>=1/2 of L1 | b^2*max | b^2*M(that) | b^2*(-(1-wp)/4 e^2) | limit | K at max, K+(that) | max L1 on x<1/2 (/x^2)")
for a in (4,6):
    ua,w,lim=limconst(a)
    for rho in ('0.2','0.5','0.8'):
        for b in (161,641,2561,10241,40961):
            for d in find_points(a,rho,b,2):
                p=d.p
                # grid: K log-spaced (band variable) and x uniform
                sigs=[4*d.Hg/(p*mpf(10)**(k/mpf(8))) for k in range(-40,49)]
                sigs=[s for s in sigs if s<mpf('0.75')]+[1-(mpf(j)/60)**2 for j in range(30,60)]
                best=(-mpf('inf'),None)
                for sg in sigs:
                    v=L1_closed(d,sg); nev+=1
                    if v>best[0]: best=(v,sg)
                    if v>0: viol['pos']+=1
                    x=sqrt(1-sg); K=4*d.Hg/(p*sg)
                    Cout=4*d.rho*a*d.uo**2/(1-d.rho)*p**(b-a)+4*d.Ha*d.Hg/(d.alpha*p**a)
                    if v>Qa(d,x)+Cout/sg+mpf(10)**(-40): viol['out']+=1
                    if 2*b*sg+2*d.gam<=mpf(1)/2:
                        nin+=1
                        Uh=-log(a-1)/2+d.uo**2/2-log(1+K/(d.V*d.that))/2-K*d.that/2-(K-d.lamo)**2/(4*d.V)
                        dW=a*sg/2+4*d.rho*b*p**(b-2)/d.V; dm=8*b*d.Hg/p+(a-1)*sg*d.lamo
                        Eerr=4*b*d.Hg*d.that/p+2*b*sg+2*d.gam+(dW*(K-d.lamo)**2+2*dm*abs(K-d.lamo))/(4*d.V)
                        if v>Uh+Eerr+mpf(10)**(-40): viol['inn']+=1
                        z0=-log(1+d.gam)/2+(d.v-d.V)*d.t**2/2-d.g2/2
                        rhs=Ups(d.V,d.t,K,d.that)+z0+(d.lamo-d.lamV)*(2*K-d.lamV-d.lamo)/(4*d.V)
                        if abs(Uh-rhs)>mpf(10)**(-40)*(1+abs(Uh)): viol['const']+=1
                        if abs((d.lamo-d.lamV)-(-d.rho*p**(b-2)*d.t-d.rho*p**(b-1)*d.b0))>mpf(10)**(-40)*p**(b-2): viol['const']+=1
                # refine the maximum in log sigma by golden section around best
                sg0=best[1]; lo_,hi_=log(sg0)-mpf('0.4'),min(log(sg0)+mpf('0.4'),log(mpf('0.75')))
                g=(sqrt(5)-1)/2; f=lambda y: L1_closed(d,mp.e**y)
                c_=hi_-g*(hi_-lo_); d_=lo_+g*(hi_-lo_); fc,fd=f(c_),f(d_)
                for _ in range(60):
                    if fc>fd: hi_,d_,fd=d_,c_,fc; c_=hi_-g*(hi_-lo_); fc=f(c_)
                    else: lo_,c_,fc=c_,d_,fd; d_=lo_+g*(hi_-lo_); fd=f(d_)
                sgm=mp.e**((lo_+hi_)/2); mx=f((lo_+hi_)/2)
                # definition at the maximiser
                dv=L1_def(d,-p*sqrt(1-sgm)); worst_def=max(worst_def,abs(dv-mx)/abs(mx))
                Kp=Kplus(d.V,d.t,d.that); M=Ups(d.V,d.t,Kp,d.that)
                if mx>0: viol['pos']+=1
                # x<1/2 region
                lowmax=max(L1_closed(d,1-(mpf(j)/60)**2)/(mpf(j)/60)**2 for j in range(1,31))
                print(f"{a} {rho} {b} {float(d.R):6.2f} {float(d.n):.3f} | {float(mx):.4e} | {float(b*b*mx):9.4f} | {float(b*b*M):9.4f} | {float(-b*b*(1-d.wp)/4*d.e**2):9.4f} | {float(lim):8.4f} | {float(4*d.Hg/(p*sgm)):.4f} {float(Kp):.4f} | {float(lowmax):.4f}")
print("evaluations",nev,"par-in tested",nin,"violations",viol,"worst |def-closed|/|closed| at maximisers",float(worst_def))
for a in (4,6,8): print("a",a,"u_a,w,limit",[float(z) for z in limconst(a)])
