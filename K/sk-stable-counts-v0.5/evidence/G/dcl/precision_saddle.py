"""Full five-equation saddle using arbitrary-precision tensor Gauss-Hermite nodes.
Tracks the nonzero overlap as the independent variable to avoid the zero solution.
"""
import csv
import sys
from math import factorial
from functools import lru_cache
from pathlib import Path
import mpmath as mp
mp.mp.dps=130
ROOT=Path(__file__).parent
phi=lambda x:mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)
Phi=lambda x:mp.erfc(-x/mp.sqrt(2))/2
ratio=lambda x:phi(x)/Phi(x)
depth=lambda x:(x+ratio(x))/2
ac=mp.findroot(lambda x:1-ratio(x)*(x+ratio(x))+2*depth(x)-2,1)
kc=ratio(ac);yc=ac-kc;ec=depth(ac);rc=1-kc-yc
c3=mp.mpf('14.40609703287438975601863536666006295557569541561578')
c4=mp.mpf('25.34496282288392683006669418260473468796870062728769')
@lru_cache(None)
def rule(n):
    # Physicists' nodes tabulated with arbitrary precision by a tridiagonal eigensolver.
    nodes,weights=mp.gauss_quadrature(n,'hermite')
    nodes=[x*mp.sqrt(2) for x in nodes]; weights=[w/mp.sqrt(mp.pi) for w in weights]
    return [(a,b,2*wa*wb) for a,wa in zip(nodes,weights) if a>0 for b,wb in zip(nodes,weights)]
def evaluate(q,level,scaled,read=False):
    Y,K,L,h,M=scaled
    y=yc+q*Y; k=kc+q*K; l=q*(rc+q*L); c=l*l/q+h*q**3;b=q*M
    d=1-q;sq=mp.sqrt(q);sd=mp.sqrt(d); cond=q*mp.sqrt(h*q);t=y+(k-l)/d
    rows=[]
    for a,z,wt in rule(level):
        w=sq*a; u=l*a/sq+cond*z
        xp=(d*t+w)/sd;xn=(d*t-w)/sd
        fp=Phi(xp);fn=Phi(xn);expo=mp.exp(y*w+u)
        massp=expo*fp;massn=fn/expo;mass=massp+massn
        ell=d*t*t/2+mp.log(mass);sg=(massp-massn)/mass
        pp=sd*(xp*massp+expo*phi(xp));nn=sd*(xn*massn+phi(xn)/expo)
        ah=(pp+nn)/mass; zeta=(pp-nn)/mass-w-(k-l)*sg
        rows.append((wt,ell,sg,w,ah,zeta))
    Z=sum(wt*mp.exp(b*el) for wt,el,*_ in rows)
    T=[wt*mp.exp(b*el)/Z for wt,el,*_ in rows]
    avg=lambda expr:sum(p*expr(*row[1:]) for p,row in zip(T,rows))
    H=avg(lambda ell,s,w,ah,z:ah)
    psi=mp.log(Z)/b
    res=((avg(lambda ell,s,w,ah,z:s*s)-q)/q**2,
         ((H-avg(lambda ell,s,w,ah,z:w*s)-k+l)/d-y-k)/q,
         (avg(lambda ell,s,w,ah,z:z*s)/d-y*q-l)/q**2,
         (avg(lambda ell,s,w,ah,z:z*z)/d**2-2*y*l-y*y*q-c)/q**2,
         ((avg(lambda ell,s,w,ah,z:ell)-psi)/b-(l*l+q*c+2*y*q*l+y*y*q*q/2)/2)/q**3)
    if not read:return res
    e=-k+H-y/2+(1-b)*(q*l+y*q*q/2)
    sigma=-k*k/2-(k-l)**2/(2*d)-c/2-y*H+y*y/4+(1-b)*(l*l+q*c-y*y*q*q/2)/2+psi
    aa=mp.findroot(lambda a:depth(a)-e,ac)
    ann=mp.log(2*Phi(aa))+(2*e-aa)**2/2-e**2
    dd=e-ec; gap=ann-sigma
    return [q,e,dd,sigma,gap,gap/dd**3,(gap/dd**3-c3)/dd,(gap/dd**3-c3-c4*dd)/dd**2,y,k,l,c,b,max(map(abs,res))]
def main():
    header='q depth delta sigma gap gap_over_delta3 cubic_remainder_over_delta4 quartic_remainder_over_delta5 y k l c breakpoint max_scaled_residual'.split()
    qvals=sys.argv[1:] or ['.003','.0008','.0002','.00004','.000008','.0000016','.00000032','.000000064','.0000000128']
    order=10
    sol=[mp.mpf(s) for s in ('.608','-.155','.24','.015','.63')]
    records=[]
    for q in map(mp.mpf,qvals):
        sol=mp.findroot(lambda *s:evaluate(q,order,s),list(sol),tol=mp.mpf('1e-28'),maxsteps=10)
        result=evaluate(q,order,sol,True)
        # A second, higher order need not share the residual of a low-order stationary point.
        check=evaluate(q,order+2,sol,True)
        assert check[-1] < mp.mpf('1e-10') and abs(check[3]-result[3])<q**5*mp.mpf('.1')
        assert result[-1]<mp.mpf('1e-22') and result[4]>0 and result[-2]>0
        records.append(result)
        with (ROOT/'precision-saddle.csv').open('w') as f:
            w=csv.writer(f);w.writerow(header);w.writerows([[mp.nstr(x,48) for x in row] for row in records])
        print('q',mp.nstr(q,3),'δ',mp.nstr(result[2],9),'c3 effective',mp.nstr(result[5],25),'c4 effective',mp.nstr(result[6],16),'c5 effective',mp.nstr(result[7],15),'m/q',mp.nstr(result[-2]/q,10),'res',mp.nstr(result[-1],4),flush=True)
    if len(records)>=3:
        # Richardson eliminates the linear term in the two effective coefficients.
        a,b=records[-2:];extrap=lambda i:(a[2]*b[i]-b[2]*a[i])/(a[2]-b[2])
        assert abs(extrap(5)-c3)<q**1.6
        assert abs(extrap(6)-c4)<q**1.3*100
        print('two-depth extrapolations',mp.nstr(extrap(5),30),mp.nstr(extrap(6),25))
if __name__=='__main__':main()
