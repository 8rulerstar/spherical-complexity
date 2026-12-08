"""Finite-overlap contact and continued positive witness at epsilon=0.01."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
P=Path(__file__).absolute().parent
E=P.parents[1]
sys.path[:0]=[str(E/'map'),str(E/'correction/cover')]
import contact as core
import alternate as alt
import slab
import replay as prior
from flint import arb as A, ctx
rat=slab.rat
slack=F('.01')
box_e=(F('.74517515'),F('.74517518'))
box_q=(F('.786'),F('.791'))
e_cross=tuple(map(F,('.74517516427582','.74517516427588')))
q_cross=tuple(map(F,('.78866946586','.78866946588')))
witness=F('.78866946587')
base_rates=core.rates
base_block=core.block

def slack_rates(x,q,e,axis=-1):
    val,grad=base_rates(x,q,e,axis)
    term=core.variable(x[3],axis==3,val.prec)
    val+=2*rat(slack)*term
    grad[3]+=2*rat(slack)
    return val,grad

@lru_cache(8192)
def shape(e,independent):
    m=2*rat(e);v=2-m-rat(slack)
    def residue(t):
        r=core.normal(t)/core.cdf(t);u=t+r
        return (1-r*u)*m*m-v*u*u
    if independent:lo,hi=A(1),A('2.5')
    else:
        t=A(slab.sep(e,slack));lo=(t-A('1e-12')).lower();hi=(t+A('1e-12')).upper()
    assert residue(lo)>0>residue(hi)
    for i in range(105):
        mid=(lo+hi)/2;t=residue(mid)
        if t>0:lo=mid
        elif t<0:hi=mid
        else:break
    return lo.union(hi)

def one_row(el,eh,independent):
    m=2*rat(el).union(rat(eh));v=2-m-rat(slack)
    t=shape(el,independent).union(shape(eh,independent))
    r=core.normal(t)/core.cdf(t);beta=(t+r)/m
    l=t*beta-m/2;g=(1-beta*beta)/2
    if independent:
        J=A(2).log()-m*m/4-beta.log()+t*t/2+core.cdf(t).log()-l*m-g*(m*m+v)
    else:J=(2*core.cdf(t)).log()-beta.log()+(1-t*r-v)/2-m*m/4
    return l,g,J

def run(independent=False):
    ctx.prec=158 if independent else 141
    ctx.cap=4
    core.proposal=lambda e,q:slab.try_par(e,q,slack)
    core.rates=slack_rates
    core.block=alt.block if independent else base_block
    core.single=lambda el,eh:one_row(el,eh,independent)
    rows=[]
    def divide(el,eh,ql,qh,full,depth=0):
        try:
            de,curv,_,_=core.enclose(el,eh,ql,qh,full)
        except (ArithmeticError,ValueError,ZeroDivisionError):
            assert depth<35
            if qh-ql>eh-el:
                mid=(ql+qh)/2
                divide(el,eh,ql,mid,full,depth+1)
                divide(el,eh,mid,qh,full,depth+1)
            else:
                mid=(el+eh)/2
                divide(el,mid,ql,qh,full,depth+1)
                divide(mid,eh,ql,qh,full,depth+1)
            return
        assert de>0
        if full:assert curv<A('-.09')
        rows.append((el,eh,ql,qh,float(de.lower()),float(curv.upper())))
    nstart=24 if independent else 16
    for j in range(nstart):
        a,b=box_q;l=a+(b-a)*j/nstart;r=a+(b-a)*(j+1)/nstart
        divide(*box_e,l,r,True)
    n=len(rows);assert n>=nstart
    assert all((a,b)==box_e for a,b,l,r,*_ in rows)
    assert rows[0][2]==box_q[0] and rows[-1][3]==box_q[1]
    assert all(v[3]==w[2] for v,w in zip(rows,rows[1:]))
    _,_,l,_=core.enclose(*box_e,box_q[0],box_q[0])
    _,_,r,_=core.enclose(*box_e,box_q[1],box_q[1])
    assert l>0>r
    print('rectangle',n,'inf de',min(row[4] for row in rows),'sup dqq',max(row[5] for row in rows),'edge slopes',l,r,flush=True)
    for i,e in enumerate(e_cross):
        value,dq=core.lower_at(e,witness)
        upper=value+dq*dq/A('.18')
        assert (upper<0 if i==0 else value>0)
        print('profile root endpoint',e,'value',value,'strong-concavity upper',upper,flush=True)
    for side,qq in enumerate(q_cross):
        bounds=[];a,b=e_cross
        for j in range(67 if independent else 64):
            count=67 if independent else 64
            _,_,dq,_=core.enclose(a+(b-a)*j/count,a+(b-a)*(j+1)/count,qq,qq,tiny=True)
            normal=dq if side==0 else -dq
            assert normal>0
            bounds.append(normal.lower())
        print('q endpoint',qq,'inward derivative lower',min(bounds),flush=True)
    divide(box_e[-1],F('.75'),witness,witness,False)
    ray=rows[n:]
    assert ray[0][0]==box_e[-1] and ray[-1][1]==F('.75')
    assert all(v[1]==w[0] for v,w in zip(ray,ray[1:])) and all(v[2]==witness==v[3] for v in ray)
    positive,_=core.lower_at(box_e[-1],witness)
    assert positive>0
    print('positive fixed q',float(witness),'through .75',len(ray),'inf de',min(r[4] for r in ray),'initial excess',positive,flush=True)
    e=(e_cross[0]+e_cross[1])/2
    _,dqq,_,_=core.enclose(e,e,witness,witness,tiny=True)
    assert dqq>A('-.4')
    assert not dqq<A('-.4')
    print('shifted q curvature bound -.4 FAIL',dqq,flush=True)
    with (P/('replay-boxes.csv' if independent else 'boxes.csv')).open('w') as fp:
        w=csv.writer(fp);w.writerow(('e_lo','e_hi','q_lo','q_hi','d_e_lower_display','d_qq_upper_display'));w.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable assertions.')
    run('--replay' in sys.argv)
