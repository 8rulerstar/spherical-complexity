"""Directed integration of DCL Appendix F. Positive a half-plane, Gaussian b.

Arb node and weight balls. Tile-wise analytic Gauss-Legendre remainder.
"""
from flint import arb as R, acb as C, ctx
from functools import lru_cache
ctx.prec=144
ONE=R(1); PI=R.pi(); SQ2=R(2).sqrt(); NORM=(2*PI).sqrt(); RADIUS=R('0.001')
A_END=18; B_END=18; Y=R('3.5'); N=54

def cdf_real(u):
    return (-u/SQ2).erfc()/2

def cdf_complex(z):
    x,y=z.real,z.imag
    # Vertical-segment integral from the real axis.
    dy=(y.abs_upper()*((y*y-x*x)/2).exp()/NORM).abs_upper()
    v=cdf_real(x.lower()).union(cdf_real(x.upper()))
    return C(v+R(0,dy), R(0,dy))

def constants(x,y):
    q,k,l,b,m=x; d=1-q; rd=d.sqrt(); t=y+(k-l)/d
    return q.sqrt(), d, rd, t, k-l, l/q.sqrt(), b, m, y

def at_a(a,c,analytic):
    rq,d,rd,t,dk,lq,b,m,y=c; w=rq*a
    up=(d*t+w)/rd;um=(d*t-w)/rd
    cdf=cdf_complex if analytic else cdf_real
    cp,cm=cdf(up),cdf(um)
    fp=(-up*up/2).exp()*rd/NORM; fm=(-um*um/2).exp()*rd/NORM
    return (w, y*w+lq*a, cp,cm, fp,fm, d*t+w, d*t-w, d*t*t/2,
            (-a*a/2).exp()/PI, dk,b,m)

def at_b(v,h):
    w,aw,cp,cm,fp,fm,dp,dm,logc,wa,dk,b,m=h
    bw=aw+b*v;rr=(-2*bw).exp();zp=cp;zn=rr*cm;z=zp+zn
    if isinstance(z,C) and not z.real>0:raise ArithmeticError('denominator')
    L=logc+bw+z.log();f=(m*L-v*v/2).exp()*wa
    sg=(zp-zn)/z;hp=(zp*dp+fp)/z;hn=(zn*dm+rr*fm)/z
    ab=hp+hn; D=hp-hn-w-dk*sg
    return (f,f*sg*sg,f*(ab-w*sg),f*D*sg,f*D*D,f*L,f*ab)

def complex_box(a0,a1,ellipse):
    h=R(a1-a0)/2;c=R(a0+a1)/2
    return C(R(c,h*(R(5)/4 if ellipse else 1)),R(0,h*R(3)/4 if ellipse else 0))

def cover(x,y,degree):
    # Double-size parameter polydisc covers central differences and a root box.
    pc=lambda v:C(R(v,RADIUS*2),R(0,RADIUS*2))
    coeff=constants(list(map(pc,x)),pc(y));envelope=[R(0)]*7
    nodal_err=[R(0)]*7;squares=[]
    def tile(a0,a1,b0,b1,depth=0):
        try:
            ca=complex_box(a0,a1,True);cb=complex_box(b0,b1,True)
            vals=at_b(cb,at_a(ca,coeff,True))
            M=[z.abs_upper() for z in vals]
            if not all(z.is_finite() for z in M) or max(M)>10**9:raise ArithmeticError('range')
        except ArithmeticError:
            assert depth<18,(a0,a1,b0,b1)
            if b1-b0>6:
                mid=(b0+b1)/2;tile(a0,a1,b0,mid,depth+1);tile(a0,a1,mid,b1,depth+1)
            else:
                mid=(a0+a1)/2;tile(a0,mid,b0,b1,depth+1);tile(mid,a1,b0,b1,depth+1)
            return
        h=(a1-a0)*(b1-b0);squares.append((a0,a1,b0,b1))
        for i in range(7):
            nodal_err[i]+=8*h*M[i]*R(2)**(1-2*degree)
        # Real integration region with only parameters complex gives a tighter envelope for Cauchy.
        vals=at_b(complex_box(b0,b1,False),at_a(complex_box(a0,a1,False),coeff,True))
        for i,z in enumerate(vals):envelope[i]+=h*z.abs_upper()
    for a0,a1 in zip([0,.25,.5,1,2,3,4,6,8,12],[.25,.5,1,2,3,4,6,8,12,18]):
        for b0 in range(-18,18,3):tile(a0,a1,b0,b0+3)
    assert max(nodal_err)<R('1e-21') and max(envelope)<R('1e10'),(nodal_err,envelope)
    return squares,nodal_err,envelope

@lru_cache(None)
def quadrature(n,lo,hi):
    half=R(hi-lo)/2;c=R(lo+hi)/2
    return [(c+h*half,w*half) for h,w in (R.legendre_p_root(n,i,True) for i in range(n))]

def integrate(x,y,tiles,errors,n):
    coeff=constants(x,y); sums=[R(0)]*7; store={}
    # b-only and a-only factors are cached because their Cartesian products dominate.
    pref={}
    for a0,a1,b0,b1 in tiles:
        if (a0,a1) not in store:
            store[a0,a1]=[(at_a(a,coeff,False),w) for a,w in quadrature(n,a0,a1)]
        if (b0,b1) not in pref:
            pref[b0,b1]=[(x[3]*v,(-2*x[3]*v).exp(),(-v*v/2).exp()*wi) for v,wi in quadrature(n,b0,b1)]
        for h,awi in store[a0,a1]:
            w,aw,cp,cm,fp,fm,dp,dm,logc,wa,dk,b,m=h
            wa=wa*awi; ra=(-2*aw).exp();hpnum=cp*dp+fp; hnpre=cm*dm+fm
            for bv,expbv,weight in pref[b0,b1]:
                rr=ra*expbv;zn=rr*cm;z=cp+zn
                L=logc+aw+bv+z.log(); f=(m*L).exp()*wa*weight
                sg=(cp-zn)/z;hp=hpnum/z;hn=rr*hnpre/z
                ab=hp+hn;D=hp-hn-w-dk*sg
                sums[0]+=f;sums[1]+=f*sg*sg;sums[2]+=f*(ab-w*sg)
                sums[3]+=f*D*sg;sums[4]+=f*D*D;sums[5]+=f*L;sums[6]+=f*ab
    return [s+R(0,err) for s,err in zip(sums,errors)]

if __name__=='__main__':
    import time
    x=list(map(R,['.8519493508922857','.06278479997349905','-.004543381820877643','.00854613099','.1718935768095464']))
    start=time.monotonic(); tiles,errors,M=cover(x,Y,N)
    print('tiles',len(tiles),'max errors',max(errors),'M',M,flush=True)
    print(integrate(x,Y,tiles,errors,N));print('seconds',time.monotonic()-start)
