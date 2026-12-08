from pathlib import Path
import sys,warnings
import numpy as np
P=Path(__file__).parent;sys.path.insert(0,str(P.parent/'deeper-gate'));sys.path.insert(0,str(P.parent/'second-residual'))
import higher8,pair
warnings.filterwarnings('ignore',category=RuntimeWarning)
b,v,c3,c4,c5,c6,a,margin=np.loadtxt(P/sys.argv[1]);e=.758;t=2-v/(2-2*e)-a-margin
for mode in ['leg','alt']:
    higher8.gate=lambda q,x,y,m,v,a:pair.gate(q,x,y,m,v,a,t)
    qs=np.r_[.005,.02,.04,.06,.10,.2,.3,.4,.5,np.arange(.52,.9,.01),np.arange(.9,.981,.0025),np.arange(.982,.996,.001)]
    j,z=higher8.evaluate(e,b,v,c3,c4,a,qs,mode=mode,shape5=c5,shape6=c6,cap=5.2504)
    j-=(t-1-np.log(t))/2
    Z=np.array([s[0] for s in z]);M=Z.copy();M[qs<.35]=np.nan
    print('8-gate',mode,'tau',t,'J',j,'max .35-.996',qs[np.nanargmax(M)],np.nanmax(M),'missing',list(qs[np.isnan(Z)]),flush=True)
    np.savetxt(P/f'8gate-{sys.argv[1][:-4]}-{mode}.txt',np.c_[qs,Z])
