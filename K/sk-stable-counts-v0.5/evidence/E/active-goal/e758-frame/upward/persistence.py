"""Verify monotonicity of the explicit translated witness over a specified depth interval."""
from flint import arb as I,ctx
import sys
ctx.prec=114
lo=sys.argv[1] if len(sys.argv)>1 else '.758075'
assert lo in ('.758075','.758066')
q=I('.9425');x,y=(I('.0875276916','1.51e-11'),I('.7670909083','5.51e-11')) if lo=='.758075' else (I('.0875277784','4.27e-11'),I('.7670919382','6.35e-11'))
v=I('.55005','1.45e-13');r=v.sqrt();m=2*I(lo).union(I('.7632'));a=I('-.098');tau=I('.95853305785124')
s=[1,-1];alpha=[i*x/(1+i*q).sqrt() for i in s];beta=[r/(1+i*q).sqrt() for i in s]
R=[1+i*y-c*c for i,c in zip(s,alpha)];D=[c*d for c,d in zip(alpha,beta)]
B=[u*(m+d)+w*rr for u,d,w,rr in zip(alpha,D,beta,R)]
ds=[u*u*(m+d)+2*d*rr for u,d,rr in zip(alpha,D,R)]
lm=I('-.0005413');vm=I('.998081')
lp=(2*a-sum(ds)-R[1]*lm)/R[0]
vp=(2*(v+a*a+tau)-sum(z*z for z in B)-R[0]*(D[0]+lp)**2-R[1]*(D[1]+lm)**2-R[1]*vm)/R[0]
dell=-sum(z*z for z in alpha)/R[0]
dvp=(-2*sum(w*z for w,z in zip(B,alpha))-2*R[0]*(D[0]+lp)*dell)/R[0]
dr=r*q*x/(1-q*q)-lp*dell/2-(1-1/vp)*dvp/2
assert dr>I('.538') and vp>0
print('e from',lo,'to .7632, positive parity squared length',vp,'derivative w.r.t. m',dr)
assert not dr>I('.6') and dr<I('.6')
print('comparison .538, .6:',dr>I('.538'),dr>I('.6'))
