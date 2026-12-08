import sys
from rayleigh import evaluate
import numpy as np
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
if __name__=='__main__':
    for method in ('leg','lag'):
        for e in (.755,):
            p=[.055,.537,.076,-.0142,-.139]
            qs=np.r_[np.linspace(.01,.95,48),.96,.97,.98,.985,.99,.993,.996,.998,.999]
            J,z=evaluate(e,*p,qs,method,int(sys.argv[1]))
            print(method,e,J,flush=True)
            for q,res in zip(qs,z):
                print(q,*res,flush=True)
