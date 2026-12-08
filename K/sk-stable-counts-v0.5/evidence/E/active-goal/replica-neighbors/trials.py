"""One-dimensional finite-path coupled replacement for a tagged SK spin and one neighbor."""
import csv
from pathlib import Path
from math import log,sqrt,exp,comb
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import log_ndtr,ndtr
from scipy.optimize import brentq
D=Path(__file__).resolve().parents[1]
def read(e):
    if e==.763:
        rows=list(csv.DictReader((D/'energy-neighbors'/'high-thermal-trial.csv').open()))
        return float(rows[0]['beta']),np.r_[0.,[float(r['right']) for r in rows]],np.array([float(r['gamma']) for r in rows])
    rows=list(csv.DictReader((D/'ground-lower'/'point-bounds.csv').open()))
    row=next(r for r in rows if r['mesh']=='350' and float(r['e'])==e)
    return float(row['beta']),np.array([0.,*[float(row[f'q{j}']) for j in [1,2,3]]]),np.array([float(row[f'mass{j}_scaled']) for j in [1,2,3]])
def logcosh(x):return np.logaddexp(x,-x)
class Trial:
    def __init__(self,e,den=240,path=None):
        self.e=e;self.B,self.q,self.c=read(e) if path is None else path;diff=np.diff(self.q);self.den=den
        self.rad=np.ceil((self.c*diff+11*np.sqrt(diff))*den).astype(int)+1;self.length=np.r_[0,np.cumsum(self.rad)]
        self.x=np.arange(self.length[-1]+1)/den;self.ratio=np.exp(-2*self.B*self.x)
        self.offs=[np.arange(-r,r+1)/den for r in self.rad]
    def rec(self,z,b1,k=1):
        B=self.B;x=self.x
        R=sum(comb(k,j)*z**j*np.exp(logcosh((B-2*j*b1)*x)-logcosh(B*x)) for j in range(1,k+1))
        f=(np.log1p(self.ratio)+np.log1p(R))/B
        for i in reversed(range(len(self.c))):
            g=self.c[i];width=self.q[i+1]-self.q[i];r=self.rad[i];l=self.length[i];t=self.offs[i]
            K=np.exp(-(t-g*width)**2/(2*width))/(self.den*sqrt(2*np.pi*width));vals=np.exp(g*f);vals[0]*=.5
            d=fftconvolve(vals,K[::-1],mode='full')
            pos=d[r:r+l+1]
            neg=np.zeros(l+1);stop=min(r,l);neg[:stop+1]=d[r-np.arange(stop+1)]
            y=np.arange(l+1)/self.den
            f=g*width/2+np.log(pos+neg*np.exp(-2*g*y))/g
        return B*f[0]
    def slope(self,b1,h=1e-4):
        return (self.rec(h,b1)-self.rec(-h,b1))/(2*h)
def target(e,b1,law='annealed'):
    m=2*e;std=1
    if law=='spectral':
        def shape(u):
            prec=1+u*u/((1+u)*(2-m));x=brentq(lambda x:x+np.exp(-x*x/2-log_ndtr(x))/np.sqrt(2*np.pi)-m*np.sqrt(prec),0,4)
            return x,(1-(m*np.sqrt(prec))*(m*np.sqrt(prec)-x))/prec,prec
        u=brentq(lambda u:(2-m)*(1+u)-shape(u)[1],0,.98)
        t,_,prec=shape(u);std=1/sqrt(prec)
    else:t=brentq(lambda x:x+np.exp(-x*x/2-log_ndtr(x))/np.sqrt(2*np.pi)-m,0,4)
    l=-2*b1*std
    return np.exp(l*t+l*l/2+log_ndtr(t+l)-log_ndtr(t))
def scan():
    for e in [.760,.762,.763]:
        S=Trial(e);B,Q=S.B,S.q[-1]
        base=S.rec(0,B/2)+B*B*(1-Q)**2/4-B*np.dot(S.c,np.diff(S.q**2))/4-B*e
        print('depth',e,'total inverse temperature',B,'top interval',1-Q,'scalar trial',base,flush=True)
        for frac in [.03,.05,.1,.15,.2,.25,.35,.5,.65,.8,1.]:
            b1=B*frac;b0=B-b1;sl=S.slope(b1);threshold=sl*np.exp(-2*b1*b0*(1-Q));w=target(e,b1);s=target(e,b1,'spectral')
            print(round(frac,3),round(sl,9),round(threshold,9),round(w,9),round(s,9),round(np.log(threshold/w),7),round(np.log(threshold/s),7))
if __name__=='__main__':scan()
