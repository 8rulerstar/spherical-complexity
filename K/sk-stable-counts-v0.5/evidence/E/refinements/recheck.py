"""[구간산술 인증] Independent moment generation and bivariate integral for refinements."""
from fractions import Fraction as F
import csv,math,sys
from pathlib import Path
import positive_cert as pc
import certify as f
import cap_verify as cv
import verify as base
from flint import acb
A,S=f.A,f.S
ROOT=f.D
oldrow=base.calc_row
# positive_cert imports its own upstream module without changing base.calc_row.
base.ctx.cap=10
base.ctx.prec=154

def plackett(t,r):
    def integrand(theta,analytic):
        return (-t*t/(1+theta.sin())).exp()
    integ=acb.integral(integrand,0,r.asin(),rel_tol=1.e-21,abs_tol=1.e-21)
    return base.cdf(t)**2+integ.real/(2*A.pi())
base.point_orth=plackett
pc.positive.base.point_orth=plackett
def rect(t,r):
    lo=plackett(t.lower(),r.lower());hi=plackett(t.upper(),r.upper())
    return lo.union(hi)

def mgf_moments(z,r,l,g,margin):
    # (X_1,X_2) completed square before subtracting the hard margin.
    vp=(1+r)/(1-2*g*(1+r));vm=(1-r)/(1-2*g*(1-r))
    var=(vp+vm)/2;sig=var.sqrt();rr=(vp-vm)/(vp+vm)
    mu=(z/(1+r)+l)*vp
    t=(mu-margin)/sig;den=rect(t,rr); scale=(1-rr*rr).sqrt()
    # MGF of X_1-margin-d inside the two-coordinate orthant.
    h=S([0,1],prec=9); t1=t+sig*h;t2=t+rr*sig*h
    dP=sig*base.normal(t1)*base.cdf((t2-rr*t1)/scale)+rr*sig*base.normal(t2)*base.cdf((t1-rr*t2)/scale)
    Acoef=((mu-margin-f.d)*h+var*h*h/2).exp()*(den+dP.integral())/den
    mm=[Acoef[j]*math.factorial(j) for j in range(9)]
    return mm

def correction(z,r,l,g,b):
    mm=mgf_moments(z,r,l,g,b)
    k,h=f.k,f.h
    Y=mm[4]-2*h*mm[2]+h*h
    Y2=mm[8]-4*h*mm[6]+6*h*h*mm[4]-4*h**3*mm[2]+h**4
    var=mm[2]-mm[1]*mm[1]
    mean=mm[1]+f.d+b
    return (1+r)/2*(-2*k*Y+2*k*k*Y2)+(mean-2*z)*(mean-2*z)/2+4*k*k*var*Y2/(1-2*k*Y)**2

def run(e,btxt):
    b=A(btxt);positive=btxt!='0'
    if positive:
        pc.positive.b=b;cv.calc_row=base.calc_row=pc.positive.row
        t,l,g,s,_=pc.single('0',btxt)
        m=A('1.5');v=A('.5');prm=(m,v,m*m+v,pc.positive.cv(l),pc.positive.cv(g),pc.positive.cv(s))
        rows=[r for r in csv.DictReader((ROOT/'positive-trials.csv').open()) if A(r['b']).overlaps(b)]
        panels=list(csv.DictReader((ROOT/('positive-boxes-'+btxt+'.csv')).open()))
        kl,kh='q_lo','q_hi';scale=1;names=('a','bshift','l','g')
    else:
        cv.calc_row=base.calc_row=oldrow
        rows=[r for r in csv.DictReader((ROOT/'trials.csv').open()) if r['e']==e]
        prm=f.params(e,0,rows[0]['t']);m,v,_,l,g,s=prm
        panels=list(csv.DictReader((ROOT/('panels-'+e+'.csv')).open()))
        kl,kh='1000q_lo','1000q_hi';scale=1000;names=('a','b','l','g')
    cs=[A(rows[2][k]) for k in ('z2','l2','g2')]
    m,v,M,l,g,J=prm
    mm=mgf_moments(m/2,A(0),l,g,b);Y0=mm[4]-2*f.h*mm[2]+f.h**2
    visits=[0,0,0];best=[None,None,None]
    def push(a,c,typ,i,depth):
        aa,cc=pc.rat(a),pc.rat(c);box=aa.union(cc);mid=(3*aa+5*cc)/8
        if typ==0: val=cv.central(box,prm,cs)[4]
        else:
            row=rows[i]
            tr=[A(row[k]) for k in names]
            val=base.upper(mid,prm,tr,False,1)[0]+base.upper(box,prm,tr,False,2)[1]*(box-mid)
            if typ==2:
                z,y,l,g=tr
                val+=correction(z,box,l,g,b)+correction(y,-box,l,g,b)+2*f.k*Y0
        if val.is_finite() and val<0:
            visits[typ]+=1;u=float(val.upper());best[typ]=u if best[typ] is None else max(u,best[typ]);return
        if depth>=14:raise AssertionError(('panel',a,c,typ,val))
        j=(a+c)/2;push(a,j,typ,i,depth+1);push(j,c,typ,i,depth+1)
    for panel in panels:
        lo=F(panel[kl])/scale;hi=F(panel[kh])/scale;mid=(lo+hi)/2
        typ={'central':0,'base':1,'four':2}[panel['method']]
        i=int(mid*500)
        if mid>=F('.998'):
            i=499 if mid<F('.999') else (500 if mid<F('.9992') else 501)
        push(lo,mid,typ,i,0);push(mid,hi,typ,i,0)
    assert all(visits)
    print('[구간산술 인증]',e,btxt,visits,best,flush=True)
if __name__=='__main__':
    for e,b in [('0.74565','0'),('0.7457','0'),('0.74574','0'),('.75','.09025'),('.75','.09')]:
        run(e,b)
