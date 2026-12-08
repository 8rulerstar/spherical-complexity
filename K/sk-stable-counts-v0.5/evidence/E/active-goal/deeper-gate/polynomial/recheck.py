"""Independent directed macro replay with a polynomialized sign inequality."""
from flint import arb as R,ctx
import sys
from decimal import Decimal as D
from pathlib import Path
ctx.prec=96
base=Path(__file__).parent
import json
cfg=json.loads((base/'law.json').read_text());v=R(cfg['vlo']).union(R(cfg['vhi']));m=2*R(cfg['e']);a=R(cfg['a'])
r=v.sqrt();b=R(cfg['b']);dims=int(cfg['moments'])
clips=[list(map(R,s.split())) for s in (base/"clipped.txt").read_text().splitlines()]
O=R(0);one=R(1)
def frame(q,x,y):
    f=(1+q)/2
    # entropy-offset + a^2/2; derivative of E(q) equals q/Q - atanh(q).
    Q=1-q*q;dq=-2*q
    edge=-Q.log()-q*((1+q)/(1-q)).log()/2+a*a/2
    de=q/Q-((1+q)/(1-q)).log()/2
    q2=Q*Q;A2=x*x
    ub=Q-A2
    cb=Q*y+q*A2
    s=ub*ub+cb*cb
    mu=m*A2*Q+2*r*x*(cb-q*Q)-a*q2
    g=-v*q*q+m*r*q*x+v*q*y
    L=2*s*(Q*g+v*(1+q*q)*A2/2)-mu*mu
    U=2*s*q2
    dx=[]
    for zA,zB,zq in ((one,O,O),(O,one,O),(O,O,one)):
        dvq=dq*zq;Dsq=2*x*zA
        du=dvq-Dsq;dc=dvq*y+Q*zB+zq*A2+q*Dsq
        ds=2*(ub*du+cb*dc)
        dmu=m*(Dsq*Q+A2*dvq)+2*r*(zA*(cb-q*Q)+x*(dc-zq*Q-q*dvq))-2*a*Q*dvq
        dg=-2*v*q*zq+m*r*(zq*x+q*zA)+v*(zq*y+q*zB)
        t=Q*g+v*(1+q*q)*A2/2
        dt=dvq*g+Q*dg+v*((1+q*q)*Dsq+2*q*zq*A2)/2
        dz=2*ds*t+2*s*dt-2*mu*dmu
        dw=2*ds*q2+4*s*Q*dvq
        dx.append((dz,dw))
    return edge,de,L,U,dx
def bank(names):
    out=[]
    for key in names:
        z=(base/f'integrals-{key}.txt').read_text().splitlines()
        t=(base/f'planes-{key}.txt').read_text().splitlines()
        assert len(z)==len(t)>0
        for lineno,(p,s) in enumerate(zip(t,z)):
            row=p.split();i,l,hi,k,hj=s.split()
            assert int(i)==lineno and len(row)==dims+6
            p_,m_=R(hi),R(hj)
            out.append((R(row[-4]),R(row[-3]),(p_+m_)/2,(p_-m_)/2))
    return [(O,O,O,O)]+out
def certify(lq,hq,planes,gap=O):
    # Independent bisection order, polynomialized residual and geometry.
    todo=[(lq,hq,-1.,1.,-1.,1.)];n=0;good=0
    while todo:
        lo,hi,l,h,s,t=todo.pop()
        n+=1
        assert n<8000000
        q=R(str(lo)).union(R(str(hi)));x=R(l).union(R(h));y=R(s).union(R(t));Q=1-q*q
        xx=x*x
        fw=(1-q)/2
        if any(x*r < -2*R(".7")*(t*fw+z) or x*r>2*R(".7")*(z+t-t*fw) for t,z in clips):
            good+=1;continue
        if xx>Q or abs(Q*y+q*xx)>Q-xx or m-r*x/(1-q)<b or m+r*x/(1+q)<b:
            good+=1;continue
        q0,x0,y0=q.mid(),x.mid(),y.mid()
        e,de,L,U,gr=frame(q,x,y);e0,_,L0,U0,_=frame(q0,x0,y0)
        dMnum=m*xx*Q+2*r*x*(Q*y+q*xx-q*Q)-a*Q*Q
        snum=(Q-xx)**2+(Q*y+q*xx)**2
        m_deriv=2*snum*Q*r*q*x-2*dMnum*xx*Q
        penalty=gap*max(O,-m_deriv.lower())
        ok=False
        for X,Y,Z,T in planes:
            c0=e0-X*x0-Y*y0+Z+T*q0
            s0=L0+U0*c0
            if s0>=0:continue
            cc=e-X*x-Y*y+Z+T*q
            if L+U*cc+penalty<0:
                ok=True;break
            ax=gr[0][0]+gr[0][1]*cc-U*X
            ay=gr[1][0]+gr[1][1]*cc-U*Y
            aq=gr[2][0]+gr[2][1]*cc+U*(de+T)
            if s0+abs(ax)*x.rad()+abs(ay)*y.rad()+abs(aq)*q.rad()+penalty<0:
                ok=True;break
        if ok:
            good+=1;continue
        j=max(range(3),key=lambda j:[float(hi-lo)*9,(h-l)*1.7,t-s][j])
        if j==0:
            mid=(hi+lo)/2
            assert mid>lo and mid<hi
            todo.extend([(lo,mid,l,h,s,t),(mid,hi,l,h,s,t)])
        elif j==1:
            mid=(l+h)/2
            assert mid>l and mid<h
            todo.extend([(lo,hi,l,mid,s,t),(lo,hi,mid,h,s,t)])
        else:
            mid=(s+t)/2
            assert mid>s and mid<t
            todo.extend([(lo,hi,l,h,s,mid),(lo,hi,l,h,mid,t)])
    assert n==2*good-1
    return n
if __name__=='__main__':
    translated=sys.argv[1]=="--translate"
    for filename in sys.argv[2 if translated else 1:]:
        p=Path(filename);fields=p.read_text().split()
        names=fields[6:];l,h=map(D,fields[1:3]);p=bank(names)
        if l>=D(".994") and translated:continue
        print(l,h,certify(l,h,p,R(".0016") if translated else O),flush=True)
