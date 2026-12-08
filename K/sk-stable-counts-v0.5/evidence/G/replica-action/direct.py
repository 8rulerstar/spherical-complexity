"""Arbitrary precision continuation near the zero-temperature bifurcation at fixed y.

Full half-line fields are integrated directly. RS fixes x=0, 1RSB imposes
breakpoint stationarity as a fifth equation. Input is the exact y offset,
not values fitted to either complexity curve.
"""
from pathlib import Path
from functools import lru_cache
import sys
import csv
import mpmath as mp

mp.mp.dps = 96
root = Path(__file__).resolve().parent
half=mp.mpf('.5')
def mills(t):
    return mp.npdf(t)/mp.ncdf(t)
def moments(t):
    mean=t+mills(t)
    m2=1+t*mean
    m3=2*mean+t*m2
    m4=3*m2+t*m3
    v=m2-mean**2
    skew=m3-3*mean*m2+2*mean**3
    c4=m4-4*mean*m3+6*mean**2*m2-3*mean**4
    kappa=c4+4*skew-3*v**2-2
    return mean,v,skew,kappa
tc=mp.findroot(lambda t:sum(moments(t)[:2])-2,1)
mc,vc,sc,kc=moments(tc)
ec=mc/2
yc=tc-mills(tc)
slope=(2+2*sc/vc)/vc**2
c3=(slope*vc)**3/6
theta=kc**2/(4*vc**3)
c5=c3*(slope*theta)**2/4

@lru_cache(None)
def grid(n):
    t,weights=mp.gauss_quadrature(n, 'hermite')
    return [(mp.sqrt(2)*t[i],weights[i]/mp.sqrt(mp.pi)) for i in range(n)]
def annealed(e):
    t=mp.findroot(lambda t:t+mills(t)-2*e, tc)
    return mp.log(2*mp.ncdf(t))+mills(t)**2/2-e**2

def solve(n, offset, block):
    y=yc+offset
    ta=mp.findroot(lambda t:t-mills(t)-y, tc)
    ka=mills(ta)
    nodes=grid(n)
    def eval_params(args, diagnostics=False):
        q=offset*args[0]
        k=ka+offset**2*args[1]
        lq=1-ta+offset*args[2]
        l=lq*q
        std=mp.sqrt(args[3]*q**3)
        x=q*args[4] if block else 0
        width=1-q
        g=mp.sqrt(width)
        t=y+(k-l)/width
        phi0=mp.log(2*mp.ncdf(y+k))+(y+k)**2/2
        weight=s2=proj=v2=hs=cross=elog=mp.mpf(0)
        data=[]
        for a,wa in nodes:
            if a < -mp.eps**half:
                continue
            if abs(a)<mp.eps**half:
                a=0
            else:
                wa*=2
            w=mp.sqrt(q)*a
            up=g*t+w/g
            un=g*t-w/g
            fp,fn=mp.ncdf(up),mp.ncdf(un)
            hp,hn=g*(up+mp.npdf(up)/fp),g*(un+mp.npdf(un)/fn)
            for b,wb in nodes:
                Y=y*w+lq*w+std*b
                f1,f2=mp.exp(Y)*fp,mp.exp(-Y)*fn
                logz=width*t**2/2+mp.log(f1+f2)
                s=(f1-f2)/(f1+f2)
                h=(hp*f1+hn*f2)/(f1+f2)
                hsign=(hp*f1-hn*f2)/(f1+f2)
                z=(hsign-w-(k-l)*s)/width-y*s
                u=z-lq*s
                dl=logz-phi0
                base=wa*wb
                fact=base*mp.exp(x*dl)
                weight+=fact
                s2+=fact*s*s
                proj+=fact*u*s
                v2+=fact*u*u
                hs+=fact*h
                cross+=fact*w*s
                elog+=fact*dl
                data.append((base,dl))
        s2,proj,v2,hs,cross,elog=[v/weight for v in (s2,proj,v2,hs,cross,elog)]
        # Projection before squaring keeps the conditional-variance residual regular.
        raw=[(s2/q-1)/offset,((hs-cross-k+l)/width-y-k)/offset**2,
             proj/(q*offset),(v2-proj**2/s2)/q**3-args[3]]
        cov=std**2+q*lq**2
        bare=l*l+q*cov+2*y*q*l+y*y*q*q/2
        L=phi0+elog
        if block:
            phi=phi0+mp.log1p(sum(z*mp.expm1(x*d) for z,d in data))/x
            raw.append(((L-phi)/x-bare/2)/q**3)
        else:
            phi=L
        if diagnostics:
            e=hs-k-y/2+(1-x)*(q*l+y*q*q/2)
            sig=-k*k/2-(k-l)**2/(2*width)-cov/2-y*hs+y*y/4+(1-x)*(l*l+q*cov-y*y*q*q/2)/2+phi
            return q,k,l,std**2,x,e,sig,max(abs(z) for z in raw)
        return tuple(raw)
    d0=slope*vc/(2*(2-vc))
    initial=(d0,mp.mpf('0'),mp.mpf('0'),mp.mpf('.0145'))
    if block:
        initial+= (theta,)
    def jacobian(*a):
        step=mp.mpf('1e-16')
        cols=[]
        for j in range(len(a)):
            plus=list(a)
            minus=list(a)
            plus[j]+=step
            minus[j]-=step
            cols.append([(u-v)/(2*step) for u,v in zip(eval_params(plus),eval_params(minus))])
        return mp.matrix(cols).T
    ans=mp.findroot(lambda *a:eval_params(a),initial,J=jacobian,solver='mdnewton',tol=mp.mpf('1e-43'),maxsteps=18)
    return eval_params(ans,True)

def run(n, offsets):
    out=[]
    for expn in offsets:
        eta=mp.power(10,-expn)
        rs=solve(n,eta,False)
        broken=solve(n,eta,True)
        q,k,l,ss,x,e,s,res=broken
        delta=e-ec
        rat=(annealed(e)-s)/delta**3
        # Compare at the same y using canonical pressure, which has the same
        # leading branch difference as fixed depth by the Legendre envelope.
        split=(rs[6]-s+(yc+eta)*(rs[5]-e))/delta**5
        assert 0<q<1 and 0<x<1 and res<mp.mpf('1e-29') and rs[-1]<mp.mpf('1e-29')
        assert abs(rat-c3)<10**3*delta and abs(split-c5)<10**5*delta
        assert abs(x/q-theta)<10**2*delta
        row=(n,expn,eta,delta,q,x,x/q,rat,split,res,rs[-1])
        out.append([mp.nstr(z,42) if not isinstance(z,int) else z for z in row])
        print('GH',n,'offset 1e-'+str(expn),'cubic',mp.nstr(rat,25),'RS-1RSB/fifth',mp.nstr(split,25),'x/q',mp.nstr(x/q,22),flush=True)
    with (root/f'direct-{n}.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow('order exponent y_offset delta q x x_over_q annealed_defect_over_delta3 canonical_RS_1RSB_split_over_delta5 scaled_residual scaled_RS_residual'.split())
        w.writerows(out)
if __name__=='__main__':
    n=int(sys.argv[1])
    run(n,[int(i) for i in sys.argv[2:]])
