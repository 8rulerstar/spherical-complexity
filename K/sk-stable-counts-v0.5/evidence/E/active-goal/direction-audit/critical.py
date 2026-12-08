"""Directed critical fourth cumulant and absolute cosine response."""
from pathlib import Path
from math import comb
import sys
from decimal import Decimal as D

sys.path.insert(0,str(Path(__file__).absolute().parent.parent/'spectral'))
from verify import P,root_increasing,free


def certified_above(interval,threshold):
    if interval.lower>D(threshold): return True
    if interval.upper<D(threshold): return False
    raise ArithmeticError('threshold inside enclosure')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    t=root_increasing(lambda a:sum(free(a)[:2])-2,1,'1.2')
    m,v,mills=free(t)
    moment=[P(1),m]
    for j in range(2,5):
        moment.append(t*moment[-1]+(j-1)*moment[-2])
    T4=sum(comb(4,j)*(1-m).positive_integer_power(4-j)*moment[j] for j in range(5))
    kappa=T4-3*(1+v).square()
    slope=2+2*mills*(m.square()-v)/v
    coef=P(-2).exp()*(16*kappa/24)*(slope/v.square()).square()
    residual=(1+P(-8).exp())/2-P(-4).exp()-8*P(-4).exp()
    for name,x in [('fourth excess',kappa),('cosine / (e-ec)^2',coef),
                   ('standardized tilt derivative',residual)]:
        print(name,x.lower,x.upper)
    assert certified_above(-coef,'3.44966')
    assert not certified_above(-coef,'3.44967')
    assert certified_above(residual,'.33') and certified_above(-kappa,'.84096')
    print('critical cosine magnitude above 3.44966 PASS; above 3.44967 FAIL')
