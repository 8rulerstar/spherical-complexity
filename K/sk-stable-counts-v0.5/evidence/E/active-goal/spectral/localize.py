"""Parameter box, cost outside a variance slab, and the comparison to C."""
import csv
from decimal import Decimal as D
from verify import HERE,E,P,I,free,cost,root_increasing,check_row,interval_check


def params(m,k,u):
    a=1+u.square()/((1+u)*k)
    shape=root_increasing(lambda t:free(t)[0]-m*a.sqrt(),0,3)
    return shape,free(shape)[1]/a,shape*a.sqrt()


def main():
    with (HERE/'replay.csv').open() as src:
        inputs=list(csv.DictReader(src))
    with (E/'margin'/'certified.csv').open() as src:
        old={D(r['e']):I(D(r['U_lo']),D(r['U_hi'])) for r in csv.DictReader(src)}
    with (HERE/'localization.csv').open('w') as out:
        writer=csv.writer(out)
        writer.writerow(('e','u_lo','u_hi','v_lo','v_hi','shape_lo','shape_hi','p_lo','p_hi',
                         'outside_slab_loss_lo','gain_over_C_lo'))
        for row in inputs:
            e=P(row['energy']); m=2*e; k=2-m
            u=P(row['u']); h=D('2e-12')
            left=P(u.lower-h); right=P(u.upper+h)
            tl,vl,pl=params(m,k,left)
            tr,vr,pr=params(m,k,right)
            assert (vl-k*(1+left)).lower>0>(vr-k*(1+right)).upper
            box=I(left.lower,right.upper)
            v=k*(1+box)
            # For |v - k(1+u)| >= .001. The very small |u-u*| error is reported.
            dist=P('.001')/k
            derivative=u.square()/(2*(1+u))
            def extension(x):
                return cost(x) if x.lower>0 else P(0) if x.upper<=0 else None
            bplus=extension(u+dist)-cost(u)-derivative*dist
            bminus=extension(u-dist)-cost(u)+derivative*dist
            upper,lower,ann,_=check_row(row)
            grow=min(bplus.lower,bminus.lower,(lower-(ann-cost(P(1)))).lower)
            assert grow>D(0)
            gain=''
            if e.lower in old:
                gain=(old[e.lower]-upper).lower
                assert gain>0
            writer.writerow((row['energy'],box.lower,box.upper,v.lower,v.upper,tl.lower,tr.upper,
                             pl.lower,pr.upper,grow,gain))
            print(row['energy'],'variance slab lower loss',grow,'gain over C',gain)
            if e.lower==D('.75'):
                assert D('.00000042')<grow<D('.00000043')
                gap=old[e.lower]-I(lower.lower,upper.upper)
                assert interval_check(gap,'.00548988','>')
                assert not interval_check(gap,'.00548989','>')
                print('gain over C > .00548988 PASS; > .00548989 FAIL')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    main()
