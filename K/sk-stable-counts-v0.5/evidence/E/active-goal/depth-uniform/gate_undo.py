"""Exact gate replacement in the mesoscopic comparison, tested on every corner."""
from fractions import Fraction as F
from itertools import product


def max_log_ratio(n,j,a,t,h):
    def logw(hist,k,tilt):
        return tilt*sum(sum(hist[l*n:l*n+k]) for l in range(2))/2-k*tilt*tilt/2
    return max(logw(hist,n,a)-logw(hist,j,t) for hist in product((a-h,a+h),repeat=2*n))


if __name__=='__main__':
    for n,j,a,t,h in [(4,2,F(-1,20),F(-1,5),F(1,500)),
                       (4,3,F(-1,5),F(-1,20),F(1,300)),(5,1,F(-1,18),F(-1,8),F(1,260))]:
        actual=max_log_ratio(n,j,a,t,h)
        predicted=(j*(a-t)**2+(n-j)*a**2)/2+(j*abs(a-t)+(n-j)*abs(a))*h
        assert actual==predicted
        assert actual>predicted-j*(a-t)**2/10
        print('N,J',n,j,'maximum over',2**(2*n),'gated corners equals',actual,
              '; reduced mismatch cost FAIL')
