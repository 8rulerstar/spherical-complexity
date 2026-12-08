"""Validated DCL stationary point. All floating inputs are proposals, all conclusions are directed."""
from pathlib import Path
import csv, sys
from flint import arb as R, arb_mat as Matrix
from quadrature import cover,integrate,N,RADIUS

ZERO_ENDPOINT=object()

class Dual:
    def __init__(self,value,der):self.v=value;self.d=der
    def coerce(self,z):return z if isinstance(z,Dual) else Dual(R(z),[R(0)]*len(self.d))
    def __add__(self,z):
        z=self.coerce(z);return Dual(self.v+z.v,[a+b for a,b in zip(self.d,z.d)])
    __radd__=__add__
    def __neg__(self):return Dual(-self.v,[-v for v in self.d])
    def __sub__(self,z):return self+-self.coerce(z)
    def __rsub__(self,z):return self.coerce(z)+-self
    def __mul__(self,z):
        z=self.coerce(z);return Dual(self.v*z.v,[a*z.v+self.v*b for a,b in zip(self.d,z.d)])
    __rmul__=__mul__
    def __truediv__(self,z):
        z=self.coerce(z);v=self.v/z.v;return Dual(v,[(a-v*b)/z.v for a,b in zip(self.d,z.d)])
    def __rtruediv__(self,z):return self.coerce(z)/self
    def log(self):return Dual(self.v.log(),[a/self.v for a in self.d])

def coordinates(x,y,target,rs):
    if rs:return [*x[:4],R(0)],x[4]
    return x[:5],x[5] if target else y

def measures(x,I,y,target,rs):
    (q,k,l,b,m),y=coordinates(x,y,target,rs)
    d=1-q;c=b*b+l*l/q
    z=I[0];ss,hw,hs,hh,LL,h=[v/z for v in I[1:]]
    psi=LL if rs else z.log()/m
    K=l*l+q*c+2*y*q*l+y*y*q*q/2
    res=[ss-q,(hw-k+l)/d-y-k,hs/d-y*q-l,hh/(d*d)-2*y*l-y*y*q-c]
    if not rs:res.append((LL-psi)/m-K/2)
    depth=-k+h-y/2+(1-m)*(q*l+y*q*q/2)
    sigma=-k*k/2-(k-l)*(k-l)/(2*d)-c/2-y*h+y*y/4+(1-m)*(l*l+q*c-y*y*q*q/2)/2+psi
    if target:res.append(sigma if target is ZERO_ENDPOINT else depth-target)
    return res,depth,sigma

def solve(mode):
    rs=(mode=='rs')
    targets={'endpoint':(R('4.0133'),ZERO_ENDPOINT),'rs':(R('2'),R('.763')),'sub':(R('3.125'),R('.763')),'super':(R('3.5'),None)}
    y,target=targets[mode]
    import numpy as np
    from scipy.optimize import brentq
    root=Path(__file__).resolve().parent.parent.parent
    sys.path.insert(0,str(root/'C/replica'))
    from tap import solve as guess_solver
    def guess_at(y):return guess_solver(y,[.85,.06,-.005,.00008,.18],24)
    if rs:
        sys.path.insert(0,str(root/'G/bray'))
        from rs_curve import PhysicalRS
        (q,k,cov,t),rate=PhysicalRS(184).solve(float(target),[.598,1.,.01455,1.01])
        proposal=[q,float(target)+q*q*k-t,q*(k-t),cov*q**1.5,2*t]
    else:
        if target is ZERO_ENDPOINT:y_proposal=brentq(lambda yy:guess_at(yy)[3],4.,4.03)
        elif target:y_proposal=brentq(lambda yy:guess_at(yy)[2]-float(target),3.1,3.145)
        else:y_proposal=float(y)
        proposal=guess_at(y_proposal)[0].tolist();proposal[3]=np.sqrt(proposal[3]);
        if target:proposal.append(y_proposal)
    c=list(map(lambda z:R(str(float(z))),proposal));dim=len(c)
    cx,cy=coordinates(c,y,target,rs)
    tiles,errors,M=cover(cx,cy,N)
    print(mode,'tiles',len(tiles),'quad',max(errors),'M',max(M),flush=True)
    def raw(x):return integrate(*coordinates(x,y,target,rs),tiles,errors,N)
    # Bound discarded tail separately for any real parameters in this box.
    tail=R('1e-50');h=R('1e-10');r=R('1e-16')
    def derivatives(c):
        slopes=[]
        for j in range(dim):
            plus=c.copy();minus=c.copy();plus[j]+=h;minus[j]-=h
            Ip,Im=raw(plus),raw(minus)
            slopes.append([(u-v)/(2*h)+R(0, M[i]*h*h/RADIUS**3/(1-(h/RADIUS)**2)+tail) for i,(u,v) in enumerate(zip(Ip,Im))])
        return slopes
    def jac(xx,raw_0,rr,slopes):
        xj=[Dual(v+R(0,rr),[R(i==j) for j in range(dim)]) for i,v in enumerate(xx)]
        jraw=[[row[i]+R(0,2*dim*M[i]*rr/RADIUS**2) for row in slopes] for i in range(7)]
        ij=[Dual(z+R(0,tail+rr*sum(v.abs_upper() for v in jraw[i])),jraw[i]) for i,z in enumerate(raw_0)]
        f,depth,sig=measures(xj,ij,y,target,rs)
        return Matrix([z.d for z in f]),depth.v,sig.v
    # A floating-point Newton matrix can safely propose a more accurate centre.
    # All derivatives in the root test itself use interval integrals on both sides.
    from scipy.optimize._numdiff import approx_derivative
    def approx_f(z):
        xx=[R(str(float(v))) for v in z]
        integ=integrate(*coordinates(xx,y,target,rs),tiles,[0]*7,10)
        return np.array([float(v) for v in measures(xx,integ,y,target,rs)[0]])
    Jnum=approx_derivative(approx_f,np.array(proposal),abs_step=1e-6)
    proposal_inv=Matrix([[R(str(float(u))) for u in row] for row in np.linalg.inv(Jnum)])
    cc=c
    for _ in range(2):
        I=raw(cc);fb=Matrix([[z] for z in measures(cc,[z+R(0,tail) for z in I],y,target,rs)[0]])
        delta=proposal_inv*fb; cc=[(v-delta[i,0].mid()).mid() for i,v in enumerate(cc)]
        assert max((u-v).abs_upper() for u,v in zip(c,cc))<RADIUS/4
    move=max((u-v).abs_upper() for u,v in zip(c,cc))
    I=raw(cc);fv,_,_=measures(cc,[z+R(0,tail) for z in I],y,target,rs)
    J,depth,sig=jac(cc,I,r,derivatives(cc))
    A=Matrix([[J[i,j].mid() for j in range(dim)] for i in range(dim)]).inv()
    B=Matrix([[R(i==j) for j in range(dim)] for i in range(dim)])-A*J
    def test(v):
        corr=A*Matrix([[z] for z in v]);return max(corr[i,0].abs_upper()+r*sum(B[i,j].abs_upper() for j in range(dim)) for i in range(dim))/r
    rat=test(fv);neg=fv.copy();neg[0]+=R('.00001');mut=test(neg)
    print('proposal move',move,'Krawczyk radius ratio',rat,'altered equation ratio',mut,flush=True)
    assert rat<1 and mut>1,(rat,mut)
    if target:
        energy_rad=R('1e-21')
        uniform=fv.copy();uniform[-1]+=R(0,energy_rad)
        uniform_mut=neg.copy();uniform_mut[-1]+=R(0,energy_rad)
        # Control for the perturbed equation is also tested at the central depth.
        uterm=test(uniform)
        assert uterm<1 and test(uniform_mut)>1
        if target is ZERO_ENDPOINT:
            assert depth>R('.76520') and sig.contains(0)
            print('entire |Sigma|<=1e-21, contraction bound',uterm,'depth',depth,flush=True)
        else:
            universal=((R('.763167018134')-target+energy_rad)*3/2)**(R(2)/3)
            assert universal<R('.0040') and sig-universal>R('.0037')
            print('entire |e-.763|<=1e-21, contraction bound',uterm,'shell upper',universal,'excess lower',(sig-universal).lower(),flush=True)
    # Check the published real tail domain contains precisely these coordinates.
    pp,yy=coordinates(cc,y,target,rs);qb,kb,lb,bb,mb=[t+R(0,r) for t in pp];yy=yy+R(0,r)
    assert qb>R('.55') and qb<R('.90') and kb>0 and kb<R('.16') and R('-.05')<lb<R('.02')
    assert R('.00001')<bb*bb<R('.0005') and 2*bb<1 and R('1.8')<yy<R('4.3')
    assert (rs or mb>0) and mb<R('.25')
    print('certified '+('q,k,l,b,y' if rs else ('q,k,l,b,m,y' if target else 'q,k,l,b,m'))+' box midpoints',*[v.str(28,radius=False) for v in cc],'radius',r,flush=True)
    print('energy',depth,'complexity',sig,flush=True)
    if target is ZERO_ENDPOINT:
        assert depth>R('.76520354') and depth<R('.76520355') and sig.contains(0)
        for name,value,tab,thresh in [('depth',depth,'.765203540763','1e-9'),('y',yy,'4.01330096717','5e-7'),('1-q',1-qb,'.1247234066','5e-8')]:
            diff=value-R(tab);assert diff.abs_upper()<R(thresh)
            print('Table II',name,'certified minus printed',diff,flush=True)
        ub=R(0)
    elif target:
        assert depth.contains(target) and sig>R('.0076') and sig<R('.02' if rs else '.008') and target<R('.76307316')
        ub=R('.003560241862917809');assert sig-ub>R('.0041')
        if rs:assert sig>R('.015') and sig-ub>R('.011')
    else:
        assert depth>R('.76414') and sig>R('.00395') and sig<R('.00396') and depth>R('.763167018134')
        ub=R(0)
    print('discrete point upper',ub,'excess',sig-ub,flush=True)
    return cc,depth,sig,ub

if __name__=='__main__':solve(sys.argv[1])
