"""Pure p, beta=1: annealed exponent A of local maxima where x=pE/sqrt(p(p-1))>2 and theta*s(x)<1 (no outlier), gap g to the pinned bound."""
import numpy as np
def Phi(x): s=np.sqrt(x*x-4); return x*x/4-.5-(x*s/4-np.log((x+s)/2))
if __name__=='__main__':
    for p in (3,4,5,6,8,10):
        B=p*(p-1); r=np.arange(0,5,.05)[:,None,None]; m=np.concatenate([-np.arange(.02,.97,.02),np.arange(.02,.97,.02)])[None,:,None]; x=np.arange(2.002,2.8,.004)[None,None,:]
        t2=1-m*m; S=r*m**p; dS=p*r*m**(p-1); s=(x-np.sqrt(x*x-4))/2; th=B*r*m**(p-2)*t2/np.sqrt(B); V=1-m**(2*p)-p*m**(2*p-2)*t2; Es=S+t2*dS/m; E=x*np.sqrt(B)/p
        A=.5*np.log((p-1)*np.e*t2)+Phi(x)-dS**2*t2/(2*p)-(E-S)**2/2; g=m**(2*p)*(E-Es)**2/(2*V); ok=(A>0)&(th*s<.95)
        for nm,v in (('gap',np.where(ok,g,-1)),('phantom',np.where(ok,np.minimum(A,g-A),-1))):
            i=np.unravel_index(v.argmax(),v.shape); R=np.broadcast_to
            print(p,nm,'r=%.2f m=%.2f E=%.4f x=%.3f A=%.5f pinned=%.5f theta*s=%.3f'%(R(r,v.shape)[i],R(m,v.shape)[i],R(E,v.shape)[i],R(x,v.shape)[i],A[i],(A-g)[i],R(th*s,v.shape)[i]))
