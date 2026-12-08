"""Directed fixed Gaussian test for the two parity channels and its gradient."""
from flint import arb as I
from pathlib import Path
import json,math,bisect
P=Path(__file__).parent;cfg=json.loads((P/'law.json').read_text());v=I(cfg['vlo']).union(I(cfg['vhi']));r=v.sqrt();m=2*I(cfg['e']);tau=I(cfg['tau']);a=I(cfg['a'])
rows=[list(map(float,s.split())) for s in (P/'gaussian-trials.txt').read_text().splitlines()]
overlaps=[s[0] for s in rows]
OH=I(0);ONE=I(1)
def eta_at(q):
    i=bisect.bisect_left(overlaps,q)
    if i==0:return rows[0][1]
    if i==len(rows):return rows[-1][1]
    l,el,_=rows[i-1];h,eh,_=rows[i];return el+(eh-el)*(q-l)/(h-l)
def trial(q,x,y):
    eta=eta_at(q);bb=-2*float(a.mid());cc=0;r0=float(r.mid());m0=float(m.mid())
    for s in (1.,-1.):
        z=1+s*q;D=s*r0*x/z;R=1+s*y-x*x/z
        W=1-4*eta*R
        if W<.05:return I(str(eta)),I(str(rows[min(bisect.bisect_left(overlaps,q),len(rows)-1)][2]))
        bb+=x*x/z*(m0+D)+2*D*R+4*eta*D*R*R/W;cc+=R*R/W
    lam=-bb/(2*max(cc,1e-12))
    return I(str(eta)),I(str(max(-20.,min(20.,lam))))
def total(q,x,y,trial,gradient=False):
    eta,lam=trial;Q=1-q*q
    edge=-Q.log()-q*((1+q)/(1-q)).log()/2
    T=-v*q*q+m*r*q*x+v*q*y
    H=v*(1+q*q)*x*x
    X=edge+T/Q+H/(2*Q*Q)-2*lam*a-2*eta*(v+a*a+tau)+a*a/2+tau-1-tau.log()
    if gradient:
        ds=[q/Q-((1+q)/(1-q)).log()/2+(-2*v*q+m*r*x+v*y)/Q+2*q*T/Q**2+v*q*x*x/Q**2+2*q*H/Q**3,
            m*r*q/Q+v*(1+q*q)*x/Q**2,v*q/Q]
    for s in (ONE,-ONE):
        zz=1+s*q;rr=x*x/zz;D=s*r*x/zz;R=1+s*y-rr
        M=m+D;E=s*m*x+r*(1+s*y)
        W=1-4*eta*R;H1=1-2*eta*R
        if not (W>0 and H1>0):return None
        z=lam+2*eta*D
        X+=lam*(rr*M+2*D*R)+eta*(E*E/zz+D*D*R)-H1.log()/2+R*R*z*z/W
        if gradient:
            aR=2*lam*D+eta*D*D+eta/H1+2*R*(1-2*eta*R)*z*z/W**2
            aD=lam*(rr+2*R)+2*eta*D*R+4*eta*R*R*z/W
            Ds=-s*D/zz;rs=-s*rr/zz
            ds[0]+=lam*rs*M-aR*rs+aD*Ds-eta*s*E*E/zz**2
            rs=2*x/zz
            ds[1]+=lam*rs*M-aR*rs+aD*s*r/zz+2*eta*s*m*E/zz
            ds[2]+=s*aR+2*eta*s*r*E/zz
    return ds if gradient else X
