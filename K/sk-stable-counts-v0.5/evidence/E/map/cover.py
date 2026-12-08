"""Continuous energy and overlap cover for the hard variance cap."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
from multiprocessing import Pool
import csv,math,sys,os
P=Path(__file__).absolute().parent
sys.path[:0]=[str(P.parent/'pair'),str(P.parent/'lower/exact')]
from pair import one,solve,evaluate,np
from verify import A,S,ctx,params,upper,entropy
ctx.prec=100
ctx.cap=3
START=F('0.6721329758'); EL=F('.74564467'); EH=F('.74564469')
LEFT=F('.745');RIGHT=F('.750')
def ball(x):
    return A(x.numerator)/x.denominator if isinstance(x,F) else A(x)
@lru_cache(None)
def prm(x):
    e=float(x);a=one(e);return params(ball(x),0,format(a[-2],'.16g'))
@lru_cache(maxsize=200000)
def proposal(ex,qx):
    e,q=float(ex),float(qx)
    l,g,J,_,t,M=one(e)
    x=solve(q,e,M,[e,e,l,min(g,0.)])
    return tuple(map(float,(*x[:3],min(x[3],-1.e-12))))
def scalar(z,x):
    m,v,M,l,g,s=prm(z)
    return -2*x[2]*m-2*x[3]*M-2*s
def chosen(el,eh,q):
    def trial_objective(e):
        x=proposal(e,q)
        ev=one(float(e))
        res,_,U,_,_=evaluate(x,float(q),float(e),ev[-1])
        y=U+0.5*(res[0]**2+res[1]**2)+2*x[2]*(2*float(e))+2*x[3]*ev[-1]
        def penalty(j):
            ar=one(float(j));return -2*x[2]*(2*float(j))-2*x[3]*ar[-1]-2*ar[2]
        return y+max(penalty(el),penalty(eh)),x
    return min((trial_objective(e) for e in (eh,(el+eh)/2)),key=lambda a:a[0])
def cover(task):
    el,eh,ql,qh=task;result=[];stack=[(el,eh,ql,qh,0)]
    while stack:
        el,eh,qa,qb,depth=stack.pop()
        if depth>50:raise ArithmeticError((el,eh,qa,qb))
        qm=(qa+qb)/2;em=(el+eh)/2
        approx,x=chosen(el,eh,qm)
        split_e=approx>=-1e-13 and eh-el>F(1,2**39)
        top=None
        if not split_e:
            mids=ball(qm);bx=ball(qa).union(ball(qb))
            trial=tuple(A(j) for j in x)
            candidates=[scalar(j,trial) for j in (el,eh)]
            try:
                at_mid=upper(mids,prm(el),trial,False,1)[0]
                grad=upper(bx,prm(el),trial,False,2)[1]
                # For fixed block parameters and q, the only e dependence is
                # -4*l*e-2*g*(4*e^2+2-2*e)-2*J(e), convex on the domain.
                extra=candidates[0].union(candidates[1]).upper()-candidates[0]
                top=(at_mid+extra+grad*(bx-mids)).upper()
            except (ValueError,ArithmeticError,ZeroDivisionError):pass
        if top is not None and top.is_finite() and top<0:
            result.append(tuple(str(y) for y in (el,eh,qa,qb))+tuple(f'{y:.17g}' for y in x)+(float(top),))
        elif split_e:
            stack.extend(((el,em,qa,qb,depth+1),(em,eh,qa,qb,depth+1)))
        else:
            stack.extend(((el,eh,qa,qm,depth+1),(el,eh,qm,qb,depth+1)))
    return result
def main():
    # Cover up through EL at every q. The additional transition strip is
    # covered outside the local concavity rectangle.
    eq=[START,*[F(i,1000) for i in range(677,745,4)],EL,EH]
    qs=sorted(set([F(i,1000) for i in range(100,999,8)]+[F('.998'),LEFT,RIGHT]))
    jobs=[(a,b,l,r) for a,b in zip(eq,eq[1:]) for l,r in zip(qs,qs[1:]) if not(a==EL and LEFT<=l<RIGHT)]
    total=0;largest=-1;area=F(0)
    with (P/'middle-boxes.csv').open('w') as out,Pool(int(os.environ.get('MAP_THREADS',4))) as pool:
        w=csv.writer(out);w.writerow(('e_lo','e_hi','q_lo','q_hi','trial_z_plus','trial_z_minus','trial_linear','trial_quadratic','excess_upper_display'))
        for i,rows in enumerate(pool.imap(cover,jobs,chunksize=2)):
            for row in rows:
                a,b,l,r=map(F,row[:4]);area+=(b-a)*(r-l);largest=max(largest,row[-1]);total+=1
            w.writerows(rows)
            if i%150==0:print('jobs',i,'/',len(jobs),'accepted',total,flush=True)
    assert area==(EH-START)*F('.898')-(EH-EL)*(RIGHT-LEFT)
    assert largest<0 and total>=len(jobs)
    print('PASS middle rectangles',total,'largest upper',largest,'exact rational area',area,flush=True)
if __name__=='__main__': main()
