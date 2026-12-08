from full import fit
import sys
import numpy as np
from pathlib import Path
if __name__=='__main__':
    n=int(sys.argv[1])
    s=fit(.97,(.050414,.861425),n,True,True)
    print(n,*s[:7],s[-1],flush=True)
    np.savetxt(Path(__file__).parent/f'potential-{n}.txt',np.r_[s[-1],s[-2]],fmt='%.16g')
