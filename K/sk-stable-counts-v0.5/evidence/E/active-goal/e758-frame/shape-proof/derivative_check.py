from channels import *
from scipy.optimize._numdiff import approx_derivative
import numpy as np
for loc in [(.01,.01,.004),(.45,-.12,.32),(.69,.24,.33),(.97,.055,.84)]:
    h=trial(*loc)
    grad=np.array([float(z) for z in total(*map(I,loc),h,True)])
    raw=approx_derivative(lambda x:float(total(*map(I,x),h)),loc,abs_step=1e-7)
    assert np.max(abs(grad-raw))<2e-6, (grad,raw)
print('fixed-channel gradients checked on 4 geometries')
