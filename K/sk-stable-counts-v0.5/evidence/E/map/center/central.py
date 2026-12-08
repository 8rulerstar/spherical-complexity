"""Directed bounds on the whole cap curve for overlaps at most 0.1."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parents[1]/'lower/exact'))
from cap_verify import A,S,ctx,calc_row,entropy,log2
from verify import normal,cdf
ctx.prec=110
ctx.cap=12

def arb(x):
    x=F(x)
    return A(x.numerator)/x.denominator

def arc(t):
    s=normal(t)/cdf(t)
    u=t+s
    V=1-s*u
    m=4/(1+(1+8*V/(u*u)).sqrt())
    v=2-m
    e=m/2
    beta=u/m
    g=(1-beta*beta)/2
    l=t*beta-e
    J=(2*cdf(t)).log()-beta.log()+(1-t*s-v)/2-e*e
    return e,v,m*m+v,l,g,J

def pressure(q,par,order):
    q=S([q,1],prec=order)
    e,v,M,l,g,J=par
    r=e-1
    z1=e+(1-e)*q+r*q*q
    z2=e-(1-e)*q+r*q*q
    lin=l+(A('.54')-A('.8')*(e-A('.70')))*q*q
    gam=g+r*q*q
    return log2+entropy((1+q)/2)+calc_row(z1,q,lin,gam,order)+calc_row(z2,-q,lin,gam,order)-4*lin*e-2*gam*M-2*J

def local(lo,hi,subpanels):
    t=arb(lo).union(arb(hi))
    te=S([t,1],prec=3)
    ee,v,M,l,g,J=arc(te)
    dj=(2*J[2]*ee[1]-2*ee[2]*J[1])/(ee[1]**3)
    if not ee[1]>0 or not dj<0: return None
    par=tuple(x[0] for x in (ee,v,M,l,g,J))
    # Physically e>=ec implies g<=0: increasing variance at fixed mean when a decreases.
    # This intersection omits only the unphysical extension of the t bracket.
    if par[4].lower()>0: return ('outside',)
    assert par[4].lower()>-2
    par=par[:4]+(par[4].intersection(A('-2').union(A(0))),par[-1])
    qmax=arb(F(1,10))
    taylor=pressure(A(0),par,10)
    def upperplus(c):
        return c.upper().max(A(0))
    fixed=taylor[4]+upperplus(taylor[6])*qmax**2+upperplus(taylor[8])*qmax**4
    if not fixed<0:return None
    peak=A(0)
    for j in range(subpanels):
        box=arb(F(j,10*subpanels)).union(arb(F(j+1,10*subpanels)))
        residual=pressure(box,par,11)[10]
        if not residual.is_finite():return None
        peak=peak.max(upperplus(residual))
        if not fixed+peak*qmax**6<0:return None
    val=fixed+peak*qmax**6
    return tuple(float(x.upper()) for x in (val,taylor[4],dj))+ (float(ee[1].lower()),)

def main(a,b):
    left=F(a);right=F(b);stack=[(left,right)];out=[]
    while stack:
        lo,hi=stack.pop()
        try:
            r=local(lo,hi,8)
        except (ArithmeticError,ValueError,ZeroDivisionError):
            r=None
        if r is not None:
            out.append((lo,hi,r));continue
        if hi-lo<F(1,10000000):raise ArithmeticError((lo,hi))
        mid=(lo+hi)/2;stack.extend([(mid,hi),(lo,mid)])
    assert out[0][0]==left and out[-1][1]==right and all(a[1]==b[0] for a,b in zip(out,out[1:]))
    print('covered',a,b,len(out),flush=True)
    return out
if __name__=='__main__':
    if not __debug__: raise ValueError('Assertions required')
    parser=argparse.ArgumentParser()
    parser.add_argument('--left',default='1.08816');parser.add_argument('--right',default='1.870')
    args=parser.parse_args()
    out=main(args.left,args.right)
    with (HERE/f'central-{args.left}-{args.right}.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(('t_left','t_right','U_minus_2J_over_q4_display_hi','quartic_hi','J_second_hi','e_derivative_lo'))
        for lo,hi,vals in out:wr.writerow((lo,hi,*vals))
