# 바닥 에너지: T=0 을 가두는 공 안의 p_* 에서 b0, beta 를 구간으로. E_*<=max H (정리) 와 E_*=P(p_*)>=max H (첸-센 상한). 필요한 것: 0<b0<=beta, m>0.
import sys,os;os.environ.setdefault('OMP_NUM_THREADS','1');os.chdir(os.path.dirname(os.path.abspath(__file__)))
from cert_yi import *;import re
for ln in open('run.log'):
    m=re.match(r'(\S+) 끝점: T\((\d+)\).*?T\((\d+)\).*?T\((\d+)\)',ln)
    if not m:continue
    n,_,a,b=m.groups();q,c=n.split('_');i,j=map(int,q.split('+'));C={i:A(1),j:num(c)};p0=A(int(a)+int(b))/2/10**9;r=A(int(b)-int(a))/2/10**9
    X=Box(C,p0,r);z=lambda f:taylor(lift(f(X.X)),lift(f(X.B)),r,1)[0];ctx.cap=X.n
    # b0 = h - ... : (b0)=C^{-1}(h,l) 의 h 성분 (= -c_h)
    def b0(o):
        q=o.s;a=q.f(0,o.p);b=o.p.sqrt()*q.f(1,o.p);d=q.f(1,o.p)+o.p*q.f(2,o.p);return (d*o.h-b*o.l)/(a*d-b*b)
    be=z(lambda o:o.beta);bb=z(b0);mm=z(lambda o:o.ty)
    def PE(o):   # Q(L,alpha) - E - T/beta (항등식이라 0 이어야 한다)
        q=o.s;b=b0(o);Dp=o.ty+o.beta*(1-o.p);D0=Dp+b*o.p;f=q.f(0,o.p);return (o.ty+b*f+o.beta*(q.X-f)+(D0/Dp).log()/b+(Dp/o.ty).log()/o.beta)/2-o.E-o.T/o.beta
    d=z(PE)
    print(n,'b0',bb.str(6),'beta',be.str(6),'m',mm.str(6),'P-E-T/beta',d.str(3),'OK' if bb>0 and be>bb and mm>0 and d.contains(0) else 'FAIL',flush=True)
