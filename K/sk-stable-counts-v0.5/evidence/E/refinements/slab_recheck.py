"""[구간산술 인증] Independent Plackett-integral and generating-function replay of the joint slab."""
import csv, functools
from fractions import Fraction as F
import slab as s
import recheck as r
A=r.A
@functools.lru_cache(None)
def energy(a,b):
    pr,_,_=s.range_params(a,b);m,v,M,l,g,J=pr;mm=r.mgf_moments(m/2,A(0),l,g,A(0));h=r.f.h
    P=mm[4]-2*h*mm[2]+h*h
    # Derivatives of the centered moments via the 2 x 2 information matrix.
    aa=mm[2]-mm[1]*mm[1];ab=mm[3]-mm[1]*mm[2];bb=mm[4]-mm[2]*mm[2];inv=1/(aa*bb-ab*ab)
    a1=mm[5]-2*h*mm[3]+h*h*mm[1]-P*mm[1];a2=mm[6]-2*h*mm[4]+h*h*mm[2]-P*mm[2];h2=4*m-2-4*r.f.d
    deriv=((a1*bb-a2*ab)*2+(-a1*ab+a2*aa)*h2)*inv
    return pr,P,deriv

def main():
    rows=[x for x in csv.DictReader((r.ROOT/'trials.csv').open()) if x['e']=='0.7457'];coeff=[A(rows[2][k]) for k in ('z2','l2','g2')];r.base.calc_row=r.cv.calc_row=r.oldrow
    li=list(csv.DictReader((r.ROOT/'slab-panels.csv').open()));area=F(0);counts=[0,0,0]
    def check(a,b,x,y,t,d):
        x0=s.rat(x);x1=s.rat(y);q=(3*x0+5*x1)/8;box=x0.union(x1);pr,Y,Yp=energy(a,b);ep=(a+b)/2;pp,Y0,_=energy(ep,ep)
        if t==0:U=r.cv.central(box,pr,coeff)[4]
        else:
            j=int((x+y)*250);tr=[A(rows[j][k]) for k in ('a','b','l','g')];sp,sm,l,g=tr
            U=r.base.upper(q,pp,tr,False,1)[0]+r.base.upper(box,pp,tr,False,2)[1]*(box-q)
            slope=-4*(l-pr[3])-2*(g-pr[4])*(4*pr[0]-2)
            if t==2:
                U+=r.correction(sp,box,l,g,A(0))+r.correction(sm,-box,l,g,A(0))+2*r.f.k*Y0
                slope+=2*r.f.k*Yp
            U+=slope*(pr[0]/2-s.rat(ep))
        if U.is_finite() and U<0:counts[t]+=1;return
        if d>27: raise ArithmeticError((a,b,x,y,t))
        p=(x+y)/2
        if y-x<(b-a)*4 and t!=0:
            check(a,ep,x,y,t,d+1);check(ep,b,x,y,t,d+1)
        else:
            check(a,b,x,p,t,d+1);check(a,b,p,y,t,d+1)
    for row in li:
        a,b,x,y=[F(row[k]) for k in ('energy_lo','energy_hi','overlap_lo','overlap_hi')];area+=(b-a)*(y-x); t=('central','base','four').index(row['method']);check(a,b,x,y,t,0)
    assert area==F('.00010')*F('.998') and all(counts)
    print('[구간산술 인증] supplied rectangles',len(li),'independent accepted',counts,'rational area',area,flush=True)
if __name__=='__main__': main()
