"""Exact rational reconstruction of fixed-depth critical Jacobi response coefficients."""
from fractions import Fraction as F
import csv
from pathlib import Path
root=Path(__file__).resolve().parent

def critical_series(v,m,depth):
    # alpha'(0) and beta'(0) of the two distinguished directions.
    a=m/(2-v)  # alpha'(0)/sqrt(v)
    # beta'(0)=v-1 also holds off the boundary at the base moment saddle.
    # q^2 resolvent response divided by v:
    # -a^2 g + g*(a+(v-1)g)^2/(1-m*g+(1-v)*g*g).
    coeff=[F(0)]*(2*depth+2)
    rhs=(a*a,2*a*(v-1),(v-1)**2)
    for j in range(1,len(coeff)):
        coeff[j]=v*(rhs[j-1] if 1<=j<=3 else 0)
        if j>1:coeff[j]+=m*coeff[j-1]
        if j>2:coeff[j]-=(1-v)*coeff[j-2]
    coeff[1]-=v*a*a
    return [tuple(coeff[2*j:2*j+2]) for j in range(1,depth+1)]

def run():
    with (root/'rational-checks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('v','m','site','diagonal_response','squared_offdiagonal_response'))
        for v in map(F,('1/2','2/3','3/4')):
            entries=critical_series(v,2-v,16)
            assert len(entries)==16 and all(x==y==v*v for x,y in entries)
            for j,(x,y) in enumerate(entries,1):w.writerow((v,2-v,j,x,y))
            wrong=critical_series(v,2-v+F(1,100),16)
            assert wrong[0][0]!=v*v and wrong[-1][0]!=v*v
            print('v',v,'16 diagonal and radial responses',v*v,'altered depth rejected',wrong[0][0],wrong[-1][0])
if __name__=='__main__':run()
