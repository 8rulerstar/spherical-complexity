"""Independent half-line quadrature, direct densities and finite differences."""
from pathlib import Path
import mpmath as mp
import csv

mp.mp.dps=54
here=Path(__file__).parent
Q=mp.mpf('.001')
B=mp.mpf(7)
nodes,weights=mp.gauss_quadrature(74,'legendre')

def grid(lo,hi):
    return [((lo+hi+(hi-lo)*u)/2,(hi-lo)*w/2) for u,w in zip(nodes,weights)]

def saddle(m):
    base=grid(0,20)
    d=2-m
    def stats(lam,prec):
        z=[(x,w*mp.exp(lam*x-prec*x*x/2)) for x,w in base]
        norm=sum(w for _,w in z)
        average=sum(w*x for x,w in z)/norm
        variance=sum(w*(x-m)**2 for x,w in z)/norm
        return average,variance
    def equations(lam,prec):
        avg,v=stats(lam,prec)
        return avg-m,prec-1-(v-d)**2/(d*d*v)
    lam,prec=mp.findroot(equations,(mp.mpf('1.2'),mp.mpf('1.02')),tol=mp.mpf('1e-47'))
    avg,v=stats(lam,prec)
    assert abs(avg-m)<mp.mpf('1e-42')
    return lam,prec,v

def signed_trial(m,lam,prec,v,overlap=Q,clip=B):
    Q,B=overlap,clip
    raw=[(h-m,w*mp.exp(lam*h-prec*h*h/2)) for h,w in grid(0,m+B)+grid(m+B,20)]
    norm=sum(w for _,w in raw)
    pairs=[(x,w/norm) for x,w in raw]
    ctr=sum(w*min(x,B) for x,w in pairs)
    s1=sum(w*x*(min(x,B)-ctr) for x,w in pairs)
    # Aggregate the upper tail into one clipped-coordinate atom.
    collapsed=pairs[:len(nodes)]+[(B,sum(w for _,w in pairs[len(nodes):]))]
    z=[min(x,B)-ctr for x,_ in collapsed]
    w=[a for _,a in collapsed]
    xw=[x*a for x,a in pairs[:len(nodes)]]+[sum(x*a for x,a in pairs[len(nodes):])]
    d=2-m;a0=d/v
    hh=[[(a0*(i+j)+a0*a0*i*j)**2 for j in z] for i in z]
    cond=[sum(ww*zv for ww,zv in zip(w,row)) for row in hh]
    total=sum(ww*zv for ww,zv in zip(w,cond))
    twice=[[h-cond[i]-cond[j]+total for j,h in enumerate(row)] for i,row in enumerate(hh)]
    mixed=sum(xw[i]*xw[j]*ww for i,row in enumerate(twice) for j,ww in enumerate(row))
    a=d/(s1*(1-Q**2));b=(d**2-Q**2*mixed/2)/s1**2
    ent=mp.mpf(0)
    for s in (-1,1):
        for i,x in enumerate(z):
            for j,y in enumerate(z):
                u=Q*(s-Q)*a*(x+y)+Q*s*b*x*y+Q*Q*twice[i][j]/2
                ent+=w[i]*w[j]*(1+s*Q)/2*((1+u)*mp.log1p(u)-u)
    sep=d**2*Q**2/(v*(1-Q**2))
    match=d**2*Q/(v*(1-Q**2))
    # Factored Gaussian Gram determinant rather than a polynomial in q.
    adjustment=-(mp.log(1-sep+match)+mp.log(1-sep-match))/2
    spin=-(1+Q)*mp.log1p(Q)/2-(1-Q)*mp.log1p(-Q)/2
    return spin-mp.log1p(-Q**2)/2+adjustment-ent

def independent_quartic(m,lam,prec,v):
    # Direct physical two-dimensional integrals of the signed and unsigned
    # statistics, followed by the moment-only Hessian inverse.
    nodes0=[(h-m,w*mp.exp(lam*h-prec*h*h/2)) for h,w in grid(0,20)]
    norm=sum(w for _,w in nodes0)
    points=[(x,w/norm) for x,w in nodes0]
    d=2-m
    v00=v01=v11=l0=l1=h2=h3=h4=mp.mpf(0)
    for x,wx in points:
        for y,wy in points:
            w=wx*wy
            X=x+y
            Z=x*x+y*y-2*v
            h=d*X/v+d*d*x*y/v**2
            v00+=w*X*X
            v01+=w*X*Z
            v11+=w*Z*Z
            l0+=w*X*(h+h*h/2)
            l1+=w*Z*(h+h*h/2)
            h2+=w*h**2
            h3+=w*h**3
            h4+=w*h**4
    g=mp.matrix([l0,l1])
    T=(g.T*mp.lu_solve(mp.matrix([[v00,v01],[v01,v11]]),g))[0]/2-h3/6-(h4-3*h2*h2)/24
    # Exact log-determinant fourth term from log(1-k*q^2/(1-q^2)).
    z=d*d/v;k=2*z+z*z
    G=k/2+k*k/4
    return mp.mpf(1)/6+G-T

if __name__=='__main__':
    references=list(csv.DictReader((here/'saddles.csv').open()))
    assert len(references)==5
    checked=[mp.mpf(v)*mp.mpf('1e-14') for v in (
       '3.2766257655883','3.8646064836539','5.06331435371820','6.257148697140576','8.5153334588691575')]
    for row,ref in zip(references,checked):
        e=mp.mpf(row['depth']);m=2*e;d=2-m
        lam,prec,v=saddle(m)
        s=v/d-1
        p=s/(d+s)
        quartic=independent_quartic(m,lam,prec,v)
        for key,val in [('variance',v),('atom',p),('quartic',quartic)]:
            assert mp.mpf(row[key+'_lower'])<val<mp.mpf(row[key+'_upper'])
        x=signed_trial(m,lam,prec,v)
        assert abs(x-ref)<mp.mpf('3e-27') and x>mp.mpf('3e-14')
        print('depth',row['depth'],'variance',mp.nstr(v,32),'atom',mp.nstr(p,32),'quartic',mp.nstr(quartic,30),'finite pair excess',mp.nstr(x,30),flush=True)
