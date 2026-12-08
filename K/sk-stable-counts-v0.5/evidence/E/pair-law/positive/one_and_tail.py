"""[구간산술 인증] One-state rates, curvature, and endpoint Hamming entropy."""
import sys
sys.dont_write_bytecode=True
from decimal import Decimal as D
from pathlib import Path
HERE=Path(__file__).absolute().parent
sys.path.insert(0,str(HERE.parents[1]/'field'))
from interval_normal import Interval as I,_density,_normal_cdf
P=I.point

def single(slack,bval='.10'):
    e=P('.75');b=P(bval);m=2*e;v=2-m-P(slack);M=m.square()+v
    def vals(t):
        s=_density(t)/_normal_cdf(t)
        return t+s,1-s*(t+s)
    def sign(t):
        u,vv=vals(t);return vv-v*(u/(m-b)).square()
    lo=D('1');hi=D('3')
    assert sign(P(lo)).lower>0>sign(P(hi)).upper
    for _ in range(86):
        mid=(lo+hi)/2;f=sign(P(mid))
        if f.lower>0:lo=mid
        elif f.upper<0:hi=mid
        else:raise ArithmeticError('shape root undefined')
    t=I(lo,hi);u=vals(t)[0]
    A=(u/(m-b)).square(); k=b*A+t*A.sqrt()
    g=(1-A)/2;lam=k-e
    S=P(2).ln()-e.square()-A.ln()/2+k.square()/(2*A)+_normal_cdf(t).ln()-lam*m-g*M
    curve=v*(2-v+2*e)/(2-v)*(2*e+v-2)
    return t,lam,g,S,curve

def H(delta):
    return -delta*delta.ln()-(1-delta)*(1-delta).ln()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    for bval,slack,q,qfail,floor,ceiling in [('.10','.001','.9997','.9996','.00168','.001681'),('.10','.0025','.9998','.9997','.00119','.0012'),('.093','.0001','.9994','.9993','.00284','.00286')]:
        t,l,g,S,K=single(slack,bval)
        assert g.upper<0 and S.lower>D(floor) and S.upper<D(ceiling) and K.upper<0
        print('margin',bval,'variance slack',slack,'one-state',S,'curvature',K,'canonical multipliers',l,g)
        gap=S-H((1-P(q))/2)
        alt=S-H((1-P(qfail))/2)
        assert gap.lower>0>alt.upper
        print('PASS endpoint q >=',q,'with entropy slack',gap)
        print('FAIL endpoint q >=',qfail,'for this Hamming bound, margin',alt)
