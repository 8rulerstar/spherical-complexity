# float helpers (trial points only): tau(e) for (c,p)=(0.9,3), b=0 (same closed form as cf3.py / certify-even cert_far.py)
import numpy as np
from scipy.special import ndtr
c,p=0.9,3; SQ=np.sqrt(1.05)
def _e_of_tau(t):
    m=np.exp(-t*t/2)/np.sqrt(2*np.pi)/ndtr(t); u=t+m; R=SQ*u
    y2=(R-p*(p-2)*(1-c)*m/(2*SQ))/(2+p*(1-c)/c); yp=(1-c)*(m*(p-2)/(2*SQ)+y2/c); return y2+yp
def tau_of_e(e):
    lo,hi=-3.0,4.0
    for _ in range(60):
        mid=0.5*(lo+hi)
        if _e_of_tau(mid)<e: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
