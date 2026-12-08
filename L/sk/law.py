"""One-dimensional calibrated law and Legendre rules using interval mpmath and rational root isolation."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,inf,nextafter
import json
import mpmath as mp
from prepare import HERE
iv=mp.iv
iv.dps=55
mp.mp.dps=95

def fr(x):
    return iv.mpf(x.numerator)/x.denominator

def leg(k,x):
    a,b=1,x
    for i in range(2,k+1): a,b=b,((2*i-1)*x*b-(i-1)*a)/i
    return b,a

def rule(n):
    zz,_=mp.gauss_quadrature(n,'legendre')
    out=[];prev=F(-1)
    for guess in zz:
        a=F(int(mp.floor(guess*mp.mpf(10)**62)),10**62)
        b=a+F(1,10**62)
        assert prev<a<b<1 and leg(n,a)[0]*leg(n,b)[0]<0
        prev=b
        x=iv.mpf([fr(a).a,fr(b).b])
        pn,pnm=leg(n,x);dp=n*(pnm-x*pn)/(1-x*x)
        wt=2/((1-x*x)*dp**2)
        out.append((x,wt))
    return out

def cc(x): return iv.mpf(str(x))
def polynomial(cs,x):
    z=cc(0)
    for c in cs[::-1]:z=z*x+c
    return z

def binr(z):
    lo=nextafter(float(z.a),-inf);hi=nextafter(float(z.b),inf)
    assert cc_bin(lo)<=z.a and cc_bin(hi)>=z.b
    return [lo,hi]
def cc_bin(f):return fr(F(f))

def average(cs,l,r,n,pieces,weight='mom',hinge=None):
    out=[cc(0) for _ in range(9 if weight=='mom' else 1)]
    w=(r-l)/pieces
    fac=w/((2*n+1)*comb(2*n,n)**2)
    for k in range(pieces):
        center=l+(k+cc('.5'))*w
        jets=[sum(comb(j,i)*cs[j]*center**(j-i) for j in range(i,len(cs))) for i in range(len(cs))]
        radius=cc('1.5')*w
        sup=iv.exp(jets[0]+sum(abs(jets[j])*radius**j for j in range(1,len(cs))))
        mag=abs(center)+radius
        for j in range(len(out)):
            er=fac*sup*(mag**j if weight=='mom' else mag+abs(hinge))
            out[j]+=iv.mpf([-er.b,er.b])
        for x,v in rules[n]:
            t=center+x*w/2
            y=v*w/2*iv.exp(polynomial(cs,t))
            if weight=='mom':
                for j in range(9):out[j]+=y;y*=t
            else:
                out[0]+=y*(t-hinge)
    return out

def header(lam):
    d,scale=cc('.758'),cc('.7')
    return [-d**2/2,lam-d*scale,cc('-.12793372120103')-scale**2/2,
           cc('.07343'),cc('-.01947'),cc('.004013'),cc('-.0004384')]
def calibrate():
    global rules
    rules={n:rule(n) for n in (12,20)}
    left=(cc('.010')-cc('1.516'))/cc('.7')
    right=(cc('5.2504')-cc('1.516'))/cc('.7')
    l0=cc('.24359201773771805')
    zs=average(header(l0),left,right,20,36)
    guess=(mp.mpf(str(float(l0.a))) - mp.mpf(str(float(zs[1].mid)))/mp.mpf(str(float(zs[2].mid))))
    # Guess may be inaccurate at binary64 roundoff. Each endpoint sign is proved.
    span=mp.mpf('3e-16')
    l1,l2=cc(mp.nstr(guess-span,60)),cc(mp.nstr(guess+span,60))
    assert average(header(l1),left,right,20,36)[1]<0
    assert average(header(l2),left,right,20,36)[1]>0
    lam=iv.mpf([l1.a,l2.b]); cs=header(lam)
    z=average(cs,left,right,20,36); mom=[a/z[0] for a in z]
    var=cc('.49')*mom[2]
    assert var>cc('.550049999997') and var<cc('.550050000003')
    single=cc('.5')*iv.ln(cc(2)/iv.pi)-cc('.758')**2/2+iv.ln(z[0]*cc('.7'))
    coeff=header(lam);raw=[lam,cc('-.12793372120103'),*coeff[3:]]
    single-=sum(u*mom[j] for j,u in enumerate(raw,1))
    tau=cc('.95853305785124');single-=cc('-.098')**2/4+(tau-1-iv.ln(tau))/2
    assert single>cc('.002603888666')
    hs=[]
    for j in range(-8,14):
        k=cc(j)/4
        integral=average(cs,k,right,20,20,'hinge',k)[0]/z[0]
        hs.append([j/4,*binr(integral)])
    d={'cbase':[binr(x) for x in cs]+[[0,0],[0,0]],
       'moments':[binr(x) for x in mom],'log_Z':binr(iv.ln(z[0])),
       'variance':binr(var),'one_state':binr(single),'lo':binr(left),'hi':binr(right),'hinges':hs,
       'nodes':[[*binr(x),*binr(w)] for x,w in rules[12]]}
    (HERE/'one-law.json').write_text(json.dumps(d,indent=1)+'\n')
    print('Certified variance',d['variance'],'and 22 clipped expectations.')
if __name__=='__main__':calibrate()
