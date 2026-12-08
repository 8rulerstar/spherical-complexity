"""Independent covariance-score implementation of the DCL 1RSB saddle, F9-F20."""
import csv
import sys
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import roots_hermitenorm, ndtr, log_ndtr
from scipy.optimize import least_squares
G=Path(__file__).resolve().parents[1]
C=G.parent/'C'/'replica'
# The old continuation provides starting points, not equations or objective values.
def read(path):
    with path.open() as f: return list(csv.DictReader(f))
starts=read(C/'tap-curve.csv')
ref={float(row['target_depth']): float(row['Sigma_TAP']) for row in read(C/'depth-slices.csv')}
@lru_cache(None)
def rule(order):
    z,w=roots_hermitenorm(order)
    b,bw=roots_hermitenorm(20 if order < 256 else 24)
    return z[z>0,None], b[None,:], (w[z>0,None]*bw[None,:])/np.pi
def evaluate(z,e,order):
    y,k,q,r,h,m=z
    a,bb,weights=rule(order)
    j=q*r; t=q*r*r+q**3*h
    sd=np.sqrt(1-q);ww=np.sqrt(q)*a; T=r*ww+np.sqrt(max(0.,q**3*h))*bb
    z1=(y+k-j+ww)/sd; z2=(y+k-j-ww)/sd
    l1=T+log_ndtr(z1); l2=-T+log_ndtr(z2)
    logZ=np.logaddexp(l1,l2)
    p=np.exp(l1-logZ); tN=np.exp(l2-logZ)
    sT=p-tN
    g1=np.exp(T-z1*z1/2-logZ)/(np.sqrt(2*np.pi)*sd)
    g2=np.exp(-T-z2*z2/2-logZ)/(np.sqrt(2*np.pi)*sd)
    sw=g1-g2
    logP=logZ-t/2-np.log(2)-log_ndtr(y+k)
    # Centering reduces cancellation in the breakpoint derivative.
    E0=np.sum(weights*logP)
    centered=logP-E0
    w=m*centered
    a0=np.sum(weights*np.expm1(w))
    normalized=weights*np.exp(w)/(1+a0)
    ex=lambda u:np.sum(normalized*u)
    G0=-(k*k)/2+y*y/4+np.log(2)+log_ndtr(y+k)
    Mtr=((j-y*q)**2+j*j+2*q*(t-y*j))
    # tr((S Q)^2) = y² q² -4y qj +2j²+2qt.
    contrast=np.sum(weights*(w*np.expm1(w)-np.expm1(w)+w))/(1+a0)
    corr=(a0-(1+a0)*np.log1p(a0))/(1+a0)
    divergence=(contrast+corr)/(m*m)
    residuals=[(ex(sT*sT)-q)/q,(ex(sw*sT)-(j-y*q))/q,
       (ex(sw*sw)-(t-2*y*j+y*y*q))/q,
       ex(g1+g2)-k,
       (divergence-Mtr/4)/q**2,
       y/2+k+(1-m)*(y*q*q/2-q*j)-e]
    action=G0+(1-m)*Mtr/4+E0+np.log1p(a0)/m
    return np.array(residuals),action-y*e
def guess(e):
    last=min(starts,key=lambda row:abs(float(row['depth'])-e));y,k,q,l,ss,m=(float(last[key]) for key in ('y','k_A','q','k_A1','conditional_variance','m1'))
    return [y,k,q,y+l/q,ss/q**3,m]
def solve(e,start,n):
    z=least_squares(lambda x:evaluate(x,e,n)[0],start,bounds=([.78,-.25,.00001,.0,0,.000001],[5,.30,.99,5.,.5,1]),xtol=1e-14,ftol=1e-14,gtol=5e-15,max_nfev=80,x_scale='jac')
    r,sig=evaluate(z.x,e,n)
    return z.x,sig,max(abs(r))
def main():
    depths=sorted(set(np.linspace(.675,.76,35).round(6)).union({.676,.68,.69,.70,.72,.74,.745,.75,.752,.754,.756,.757,.7578,.758,.76,.7631667265,.764,.765,.76520,.765203540763}))
    records=[]
    for e in depths:
        order=80 if e<=.74 else (192 if e<.76 else 672)
        z,sig,rr=solve(e,guess(e),order)
        zz,ss,rr2=solve(e,z,int(order*1.5))
        gap=abs(ss-sig)
        assert max(rr,rr2)<2e-10 and gap<4e-9, (e,rr,rr2,gap)
        if e in ref: assert abs(ss-ref[e])<2e-10,(e,ss,ref[e])
        records.append([e,ss,order,gap,max(rr,rr2),*zz])
        if len(records)%10==0: print('computed',len(records),e,ss,flush=True)
    path=G/'dcl'/'finite-curve.csv'
    with path.open('w') as f:
        out=csv.writer(f); out.writerow('depth sigma order refinement_change max_residual y k q cov_w_T_over_q conditional_variance_over_q3 breakpoint'.split());out.writerows(records)
    print(len(records),'depths. Table II root at published depth',records[-1][1],flush=True)
    assert abs(records[-1][1])<5e-9
if __name__=='__main__':main()
