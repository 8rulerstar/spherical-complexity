"""[구간산술 인증] Full target cap with quartic control at zero overlap."""
import csv,sys,math
from verify import A,S,P,ctx,entropy,log2,calc_row,params,upper,altered_pair_control

ctx.cap=6

def central(q,prm,c,order=5):
    q=S([q,1],prec=order)
    m,v,M,l,g,s=prm
    e=m/2
    t2,l2,g2=c
    z1=e+e*v/(2-v)*q+t2*q*q
    z2=e-e*v/(2-v)*q+t2*q*q
    l=l+l2*q*q
    g=g+g2*q*q
    assert g[0]<=0
    return log2+entropy((1+q)/2)+calc_row(z1,q,l,g,order)+calc_row(z2,-q,l,g,order)-2*l*m-2*g*M-2*s


def certify(energy):
    rows=[r for r in csv.DictReader((P/'cap-dual.csv').open()) if r['e']==energy]
    coeff=next(r for r in csv.DictReader((P/'cap-taylor.csv').open()) if r['e']==energy)
    c=[A(coeff[k]) for k in ('shift2','lin2','quad2')]
    prm=params(energy,rows[0]['slack'],rows[0]['t'])
    altered_pair_control(prm)
    s=prm[-1]
    assert entropy(A('.001'))<s/2
    zero=central(A(0),prm,c)
    assert all(zero[i].contains(0) for i in range(4)) and zero[4]<0
    control=A(str(math.floor(float(zero[4].mid())*1000)/1000))
    assert zero[4]>control
    print('[구간산술 인증]',energy,'s',s,'quartic',zero[4],'control below',control,'FAIL',flush=True)
    rec=[]
    def cover(a,b,i,depth=0):
        lo,hi=A(a)/1000,A(b)/1000
        mid=(lo+hi)/2
        box=lo.union(hi)
        try:
            if i is None:
                value=central(box,prm,c)[4]
            else:
                tr=tuple(A(rows[i][k]) for k in ('plus','minus','lam','gam'))
                value=upper(mid,prm,tr,False,1)[0]+upper(box,prm,tr,False,2)[1]*(box-mid)
            accepted=value.is_finite() and value<0
        except (ValueError,ZeroDivisionError,ArithmeticError):
            accepted=False
        if accepted:
            rec.append(('center' if i is None else 'middle',a,b,float(value.upper())))
        elif depth<22:
            cover(a,(a+b)/2,i,depth+1)
            cover((a+b)/2,b,i,depth+1)
        else:
            raise ArithmeticError(('uncovered',a,b,i))
    cover(0,100,None)
    for j in range(50,499):
        cover(2*j,2*j+2,j)
    assert rec[0][1]==0 and rec[-1][2]==998 and all(x[2]==y[1] for x,y in zip(rec,rec[1:]))
    with (P/('cap-boxes-'+energy+'.csv')).open('w') as f:
        w=csv.writer(f);w.writerow(['domain','1000q_low','1000q_high','upper_display']);w.writerows(rec)
    for typ in ('center','middle'):
        vals=[v for reg,a,b,v in rec if reg==typ]
        print('[구간산술 인증]',energy,typ,len(vals),'largest upper',max(vals))
    print('[구간산술 인증]',energy,'tail',entropy(A('.001')),'<',s/2)

if __name__=='__main__':
    for e in sys.argv[1:] or ['0.69','0.70','0.72','0.74']:
        certify(e)
