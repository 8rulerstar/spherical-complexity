"""Directed envelope independently clearing the conditional Gaussian Rayleigh multiplier."""
from decimal import Decimal as D
from pathlib import Path
import json,sys,bisect
from flint import arb as R,ctx
ctx.prec=100
p=Path(__file__).parent.parent/'shape-proof'
cfg=json.loads((p/'law.json').read_text());v=R(cfg['vlo']).union(R(cfg['vhi']));r=v.sqrt();m=2*R(cfg['e']);a=R(cfg['a']);tau=R(cfg['tau']);b=R(cfg['b'])
z0=R(0);o=R(1);two=R(2)
clips=[list(map(R,row.split())) for row in (p/'clipped.txt').read_text().splitlines()]
ref=[list(map(float,row.split())) for row in (p/'gaussian-trials.txt').read_text().splitlines()]
def eta(q):
    i=min(range(len(ref)),key=lambda i:abs(ref[i][0]-q))
    return R(str(ref[i][1]))
def frame(q,x,y,t,dr=False):
    Q=1-q*q;X=x*x
    T=-v*q*q+m*r*q*x+v*q*y;diff=((1+q)/(1-q)).log()
    base=-Q.log()-q*diff/2+T/Q+v*(1+q*q)*X/(2*Q**2)
    Z=base-2*t*(v+a*a+tau)+a*a/2+tau-1-tau.log();B=-2*a;C=z0
    if dr:
        gB=[z0,z0,z0];gC=[z0,z0,z0]
        gZ=[m*r*q/Q+v*(1+q*q)*x/Q**2,v*q/Q,
             q/Q-diff/2+(-2*v*q+m*r*x+v*y)/Q+2*q*T/Q**2+v*q*X/Q**2+2*v*q*(1+q*q)*X/Q**3]
    for sign in [1,-1]:
        gap=1+sign*q;xp=x*x/gap;j=sign*r*x/gap;z=1+sign*y-xp
        f=sign*m*x+r*(1+sign*y);w=1-4*t*z;h=1-2*t*z
        if not (w>0 and h>0):return None
        c=z*z/w
        Z+=t*(f**2/gap+j*j*z)-h.log()/2+4*t*t*j*j*c
        B+=xp*(m+j)+2*j*z+4*t*j*c;C+=c
        if dr:
            for i,(dg,dx,dy) in enumerate([(0,1,0),(0,0,1),(sign,0,0)]):
                dp=(2*x*dx-xp*dg)/gap
                dj=(sign*r*dx-j*dg)/gap;dz=sign*dy-dp;df=sign*(m*dx+r*dy)
                dc=(2*z+4*t*c)*dz/w
                gC[i]+=dc
                gB[i]+=dp*(m+j)+xp*dj+2*(dj*z+j*dz)+4*t*(dj*c+j*dc)
                gZ[i]+=t*(2*f*df/gap-(f/gap)**2*dg+2*j*dj*z+j*j*dz+dz/h)+4*t*t*(2*j*dj*c+j*j*dc)
    V=4*C;S=V*Z-B*B
    if dr:
        H=q*r*x/Q
        for sign in (1,-1):
            den=1+sign*q
            H+=2*t*sign*x*(sign*m*x+r*(1+sign*y))/den
        dm=V*H-2*B*x*x*(1/(1+q)+1/(1-q))
        return S,V,[(4*gC[i]*Z+V*gZ[i]-2*B*gB[i],4*gC[i]) for i in range(3)],dm
    return S,V
def bank(keys):
    out=[(z0,z0,z0,z0)]
    for name in keys:
        dest=Path(__file__).parent if (Path(__file__).parent/f'planes-{name}.txt').exists() else p
        lines=(dest/f'planes-{name}.txt').read_text().splitlines()
        vals=(dest/f'integrals-{name}.txt').read_text().splitlines()
        assert len(lines)==len(vals)>0
        for i,(t,v) in enumerate(zip(lines,vals)):
            m=t.split();k,_,zp,_,zm=v.split();assert i==int(k) and len(m)==14
            u,w=R(zp),R(zm);out.append((R(m[-4]),R(m[-3]),(u+w)/2,(u-w)/2))
    return out
def certify(lo,hi,planes,gap=R('.00010')):
    cells=[(lo,hi,-1.,1.,-1.,1.)];ct=0;leaf=0
    while cells:
        l,u,h,j,k,z=cells.pop();ct+=1;assert ct<6000000
        q=R(str(l)).union(R(str(u)));x=R(h).union(R(j));y=R(k).union(R(z))
        Q=1-q*q;X=x*x;f=(1-q)/2
        if X>Q or abs(Q*y+q*X)>Q-X or m-r*x/(1-q)<b or m+r*x/(1+q)<b or any(x*r < -R('1.4')*(k*f+c) or x*r>R('1.4')*(c+k-k*f) for k,c in clips):
            leaf+=1;continue
        cq,cx,cy=q.mid(),x.mid(),y.mid();ok=False
        for t in (eta(float(cq)),z0):
            center=frame(cq,cx,cy,t);box=frame(q,x,y,t,True)
            if center is None or box is None:continue
            s0,v0=center;sb,vb,der,dm=box
            pen=gap*max(z0,dm.upper())
            for a0,b0,w0,w1 in planes:
                c0=w0+w1*cq-a0*cx-b0*cy;mid=s0+v0*c0
                if mid>=0:continue
                rr=w0+w1*q-a0*x-b0*y
                if sb+vb*rr+pen<0 or mid+pen+abs(der[0][0]+der[0][1]*rr-vb*a0)*x.rad()+abs(der[1][0]+der[1][1]*rr-vb*b0)*y.rad()+abs(der[2][0]+der[2][1]*rr+vb*w1)*q.rad()<0:
                    ok=True;break
            if ok:break
        if ok:leaf+=1;continue
        axis=max(range(3),key=lambda i:[float(u-l)*8,(j-h)*1.6,z-k][i])
        if axis==0:
            mid=(l+u)/2;assert mid>l and mid<u,(q,x,y)
            cells.extend([(l,mid,h,j,k,z),(mid,u,h,j,k,z)])
        elif axis==1:
            mid=(j+h)/2;assert mid>h and mid<j,(q,x,y)
            cells.extend([(l,u,h,mid,k,z),(l,u,mid,j,k,z)])
        else:
            mid=(z+k)/2;assert mid>k and mid<z,(q,x,y)
            cells.extend([(l,u,h,j,k,mid),(l,u,h,j,mid,z)])
    assert ct==2*leaf-1;return ct
if __name__=='__main__':
    for f in sys.argv[1:]:
        row=Path(f).read_text().split();assert row[0]=='PASS'
        print(row[1],row[2],certify(D(row[1]),D(row[2]),bank(row[6:])),flush=True)
